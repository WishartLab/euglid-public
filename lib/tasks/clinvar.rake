# ClinVar VCF import tasks.
# Ported from genomes/management/commands/import_clinvar.py.
#
# Source: https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/weekly/

require "zlib"
require "net/http"
require "uri"
require "digest"
require "fileutils"

namespace :clinvar do
  BATCH_SIZE        = 5_000
  PROGRESS_INTERVAL = 100_000

  CLINVAR_BASE_URL = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/weekly".freeze
  CLINVAR_VCF_NAME = "clinvar.vcf.gz".freeze

  desc "Download latest ClinVar VCF from NCBI and import. [DEST=/dir] [KEEP=1] [CLEAR=1] [SKIP_MD5=1]"
  task fetch_and_import: :environment do
    dest_dir = ENV["DEST"].presence || Rails.root.join("data", "clinvar").to_s
    FileUtils.mkdir_p(dest_dir)

    vcf_path = File.join(dest_dir, CLINVAR_VCF_NAME)
    md5_path = "#{vcf_path}.md5"

    puts "Destination: #{dest_dir}"
    download_clinvar_file("#{CLINVAR_BASE_URL}/#{CLINVAR_VCF_NAME}", vcf_path)
    download_clinvar_file("#{CLINVAR_BASE_URL}/#{CLINVAR_VCF_NAME}.md5", md5_path)

    if ENV["SKIP_MD5"].to_s == "1"
      puts "Skipping MD5 verification (SKIP_MD5=1)."
    else
      verify_clinvar_md5(vcf_path, md5_path)
    end

    ENV["FILE"] = vcf_path
    Rake::Task["clinvar:import"].invoke

    if ENV["KEEP"].to_s == "1"
      puts "Keeping downloaded files in #{dest_dir} (KEEP=1)."
    else
      File.delete(vcf_path) if File.exist?(vcf_path)
      File.delete(md5_path) if File.exist?(md5_path)
      puts "Removed downloaded files (pass KEEP=1 to retain them)."
    end
  end

  desc "Import ClinVar VCF (plain or gzip) into clinvar_variants. FILE=/path [CLEAR=1]"
  task import: :environment do
    file_path = ENV["FILE"] || abort("Missing FILE=/path/to/clinvar.vcf[.gz]")
    abort("Not found: #{file_path}") unless File.file?(file_path)

    # Which weekly release this is (X4). Read before any row changes, so a file
    # whose header cannot be read is said up front rather than after an import.
    file_date = VcfFileDate.read(file_path)
    puts "ClinVar release: #{file_date || 'not stated in the header (no ##fileDate)'}"

    cleared = ENV["CLEAR"].to_s == "1"
    if cleared
      puts "Truncating clinvar_variants..."
      ActiveRecord::Base.connection.execute("DELETE FROM clinvar_variants")
      puts "Cleared."
    end
    earlier_rows = !cleared && ClinvarVariant.exists?
    earlier_release = ReferenceDataRelease.find_by(source: ClinvarRunAnnotator::RELEASE_SOURCE)&.version

    puts "Importing ClinVar from #{file_path}"
    started = Time.now
    total = inserted = skipped = 0
    batch = []

    # ClinVar VCFs are BGZF (block-gzip, a concatenation of many gzip
    # streams). Ruby's Zlib::GzipReader only reads the FIRST stream and
    # stops at its trailer, so we'd silently see only the VCF header
    # block (~64 KB) and count zero records. Shell out to gunzip, which
    # natively handles multi-stream gzip / BGZF.
    io =
      if file_path.end_with?(".gz")
        IO.popen(["gunzip", "-c", "--", file_path], "rb")
      else
        File.open(file_path, "r")
      end

    begin
      io.each_line do |line|
        next if line.start_with?("#")

        record = parse_clinvar_line(line)
        if record.nil?
          skipped += 1
          next
        end

        now = Time.current
        record[:imported_at] = now
        record[:created_at]  = now
        record[:updated_at]  = now
        batch << record
        total += 1

        if batch.size >= BATCH_SIZE
          ClinvarVariant.insert_all(batch, returning: false, unique_by: :index_clinvar_variants_on_variation_id)
          inserted += batch.size
          batch.clear
        end

        if (total % PROGRESS_INTERVAL).zero?
          elapsed = Time.now - started
          rate = elapsed.positive? ? total / elapsed : 0
          puts "  Processed #{format('%d', total)} records (#{format('%.0f', rate)}/sec, #{format('%.1fs', elapsed)})"
        end
      end

      if batch.any?
        ClinvarVariant.insert_all(batch, returning: false, unique_by: :index_clinvar_variants_on_variation_id)
        inserted += batch.size
      end
    ensure
      io.close
    end

    if io.respond_to?(:pid) && !$?.success?
      abort("gunzip failed for #{file_path} (exit #{$?.exitstatus}). File may be truncated or corrupt.")
    end

    elapsed = Time.now - started
    final_count = ClinvarVariant.count

    # Without CLEAR=1 the insert skips variations already present, so rows from
    # the earlier load keep that load's classification and the table is not one
    # release. Said in the release itself rather than left to be remembered.
    version = if earlier_rows
      "#{file_date || 'unstated release'} added to an earlier load " \
        "(#{earlier_release || 'release not recorded'}); variations already present kept " \
        "their earlier classification. Reload with CLEAR=1 for a single release"
    else
      file_date
    end
    if total.positive?
      ReferenceDataRelease.record!(source: ClinvarRunAnnotator::RELEASE_SOURCE, version: version,
                                   record_count: final_count,
                                   sha256: Digest::SHA256.file(file_path).hexdigest)
    end

    puts "---"
    puts "Import complete in #{format('%.1fs', elapsed)}:"
    puts "  Records processed: #{total}"
    puts "  Records skipped:   #{skipped}"
    puts "  Records inserted:  #{inserted}"
    puts "  Total in table:    #{final_count}"
    puts "  Release recorded:  #{version || 'not stated'}"

    if total.zero? && File.size(file_path) > 1024
      abort("ERROR: zero records imported from a #{File.size(file_path)}-byte file. " \
            "Re-run with KEEP=1 and inspect with: gunzip -c <file> | head")
    end
  end
end

# --- helpers (top-level so they're accessible inside the rake task) ---

def parse_clinvar_line(line)
  parts = line.chomp.split("\t", 9)
  return nil if parts.size < 8

  chrom_raw, pos_str, var_id, ref, alt = parts[0], parts[1], parts[2], parts[3], parts[4]
  info_str = parts[7]

  pos = Integer(pos_str, 10) rescue nil
  return nil unless pos
  variation_id = Integer(var_id, 10) rescue nil
  return nil unless variation_id

  info = parse_clinvar_info(info_str)
  alt = alt.split(",", 2).first if alt.include?(",")

  {
    chrom:                    normalize_clinvar_chrom(chrom_raw),
    pos:                      pos,
    ref:                      ref,
    alt:                      alt,
    variation_id:             variation_id,
    allele_id:                safe_int(info["ALLELEID"]),
    rs_id:                    info["RS"] ? "rs#{info['RS']}" : "",
    clinical_significance:    info["CLNSIG"]    || "",
    conflicting_significance: info["CLNSIGCONF"] || "",
    review_status:            info["CLNREVSTAT"] || "",
    disease_names:            info["CLNDN"]     || "",
    disease_db_ids:           info["CLNDISDB"]  || "",
    gene_info:                info["GENEINFO"]  || "",
    molecular_consequence:    info["MC"]        || "",
    variant_type:             info["CLNVC"]     || "",
    variant_type_so:          info["CLNVCSO"]   || "",
    origin:                   info["ORIGIN"]    || "",
    hgvs:                     info["CLNHGVS"]   || "",
    other_identifiers:        info["CLNVI"]     || "",
    af_esp:                   safe_float(info["AF_ESP"]),
    af_exac:                  safe_float(info["AF_EXAC"]),
    af_tgp:                   safe_float(info["AF_TGP"])
  }
end

def normalize_clinvar_chrom(chrom)
  return chrom if chrom.start_with?("chr")
  return "chrM" if chrom == "MT"
  "chr#{chrom}"
end

def parse_clinvar_info(info)
  result = {}
  info.split(";").each do |entry|
    if entry.include?("=")
      key, value = entry.split("=", 2)
      result[key] = value
    else
      result[entry] = true
    end
  end
  result
end

def safe_int(val)
  return nil if val.nil?
  Integer(val.to_s, 10)
rescue ArgumentError, TypeError
  nil
end

def safe_float(val)
  return nil if val.nil?
  Float(val.to_s)
rescue ArgumentError, TypeError
  nil
end

# Stream a remote file to disk via Net::HTTP, following redirects.
# Prints progress so long downloads aren't silent.
def download_clinvar_file(url, dest_path, redirect_limit: 5)
  raise "Too many redirects fetching #{url}" if redirect_limit.negative?

  uri = URI.parse(url)
  puts "Downloading #{uri} -> #{dest_path}"
  started = Time.now

  Net::HTTP.start(uri.host, uri.port, use_ssl: uri.scheme == "https", open_timeout: 30, read_timeout: 300) do |http|
    http.request_get(uri.request_uri) do |response|
      case response
      when Net::HTTPSuccess
        total_size = response["content-length"]&.to_i
        downloaded = 0
        last_report = 0
        File.open(dest_path, "wb") do |file|
          response.read_body do |chunk|
            file.write(chunk)
            downloaded += chunk.bytesize
            if total_size && total_size.positive? && (downloaded - last_report) >= 50 * 1024 * 1024
              pct = (downloaded.to_f / total_size * 100).round(1)
              puts "  #{format('%.1f', downloaded / 1024.0 / 1024.0)} MB / #{format('%.1f', total_size / 1024.0 / 1024.0)} MB (#{pct}%)"
              last_report = downloaded
            end
          end
        end
        elapsed = Time.now - started
        mb = downloaded / 1024.0 / 1024.0
        rate = elapsed.positive? ? mb / elapsed : 0
        puts "  Downloaded #{format('%.1f', mb)} MB in #{format('%.1fs', elapsed)} (#{format('%.1f', rate)} MB/s)"
      when Net::HTTPRedirection
        File.delete(dest_path) if File.exist?(dest_path)
        new_url = response["location"]
        new_url = URI.join(url, new_url).to_s unless new_url.start_with?("http")
        download_clinvar_file(new_url, dest_path, redirect_limit: redirect_limit - 1)
      else
        File.delete(dest_path) if File.exist?(dest_path)
        abort("Download failed (#{response.code} #{response.message}) for #{url}")
      end
    end
  end
end

# Verify the VCF against NCBI's published MD5. The .md5 file is of the form:
#   <md5sum>  clinvar.vcf.gz
def verify_clinvar_md5(vcf_path, md5_path)
  expected = File.read(md5_path).strip.split(/\s+/).first
  abort("Could not parse expected MD5 from #{md5_path}") if expected.nil? || expected.empty?

  puts "Verifying MD5 (expected #{expected})..."
  digest = Digest::MD5.new
  File.open(vcf_path, "rb") do |f|
    while (chunk = f.read(1024 * 1024))
      digest.update(chunk)
    end
  end
  actual = digest.hexdigest

  if actual.casecmp(expected).zero?
    puts "  MD5 OK"
  else
    abort("MD5 mismatch for #{vcf_path}: expected #{expected}, got #{actual}")
  end
end
