require "digest"
require "fileutils"
require "net/http"
require "open3"
require "tempfile"

module RegulatoryData
  # Builds tmp/regulatory/pea_atlas/pea.tsv, the inferred garden pea source read
  # by PeaAtlasAdapter. It downloads three pinned, checksum-verified inputs,
  # exports the proteins of the browsed pea assembly with their NCBI GeneIDs,
  # and runs bioservice/scripts/build_pea_atlas_network.py (DIAMOND + numpy),
  # which maps pea genome v1a genes to this assembly and scores co-expression.
  # Nothing is written to PostgreSQL; `regulatory:backfill_genome` ingests the file.
  class PeaAtlasBuilder
    ACCESSION = "GCF_024323335.1".freeze
    SCRIPT = "bioservice/scripts/build_pea_atlas_network.py".freeze
    ALLOWED_HOSTS = %w[zenodo.org urgi.versailles.inrae.fr].freeze
    SOURCES = [
      { id: "atlas", file: "Transcriptomic_atlas_100625.xlsx", md5: "6766d6991c98d3b0d8dc16981697240a",
        url: "https://zenodo.org/api/records/15635249/files/Transcriptomic_atlas_100625.xlsx/content" },
      { id: "tf_catalogue", file: "Pisum_sativum_TF_dataset.xlsx", md5: "9c44206bb5a323caa9b99ad61deaf732",
        url: "https://zenodo.org/api/records/7968044/files/" \
             "Pisum%20sativum%20TF%20dataset%20-%20Table%201%20and%20Table%202.xlsx/content" },
      { id: "v1a_proteins", file: "Pisum_sativum_v1a_prot.fa", md5: "80b2c146c9cfdf3d751fd40fa13e1da0",
        url: "https://urgi.versailles.inrae.fr/download/pea/Pisum_sativum_v1a_prot.fa" }
    ].freeze

    class Error < StandardError; end

    def initialize(root: Rails.root.join("tmp/regulatory/pea_atlas"), threads: 4)
      @root = Pathname(root)
      @threads = threads.to_i.clamp(1, 64)
    end

    # Returns the script's summary: mapping status counts and co-expression stats.
    def run!
      inputs = SOURCES.to_h { |source| [ source[:id], fetch(source) ] }
      proteins = export_proteins
      stdout, stderr, status = Open3.capture3(
        { "OMP_NUM_THREADS" => @threads.to_s, "OPENBLAS_NUM_THREADS" => @threads.to_s },
        python, "-I", Rails.root.join(SCRIPT).to_s,
        "--atlas", inputs["atlas"].to_s, "--tf-catalogue", inputs["tf_catalogue"].to_s,
        "--v1a-proteins", inputs["v1a_proteins"].to_s, "--refseq-proteins", proteins.to_s,
        "--diamond", diamond, "--threads", @threads.to_s, "--out-dir", @root.to_s,
        chdir: Rails.root.join("bioservice").to_s
      )
      raise Error, "Pea atlas build failed (exit #{status.exitstatus}): #{stderr.lines.last(15).join}" unless status.success?

      JSON.parse(stdout.lines.last)
    end

    private

    def fetch(source)
      dir = @root.join("sources")
      FileUtils.mkdir_p(dir)
      path = dir.join(source[:file])
      return path if path.file? && Digest::MD5.file(path).hexdigest == source[:md5]

      uri = URI(source[:url])
      raise Error, "Refusing to download from #{uri.host}" unless uri.scheme == "https" && ALLOWED_HOSTS.include?(uri.host)

      Tempfile.create([ source[:id], ".part" ], dir) do |file|
        file.binmode
        Net::HTTP.start(uri.host, uri.port, use_ssl: true, open_timeout: 30, read_timeout: 300) do |http|
          http.request_get(uri.request_uri) do |response|
            raise Error, "#{source[:id]}: HTTP #{response.code} from #{uri.host}" unless response.is_a?(Net::HTTPSuccess)

            response.read_body { |chunk| file.write(chunk) }
          end
        end
        file.flush
        file.fsync
        actual = Digest::MD5.file(file.path).hexdigest
        raise Error, "#{source[:id]}: checksum #{actual} is not the pinned #{source[:md5]}; the source changed" unless actual == source[:md5]

        File.rename(file.path, path)
      end
      path
    end

    # One protein per gene, keyed by NCBI GeneID, with its chromosome so the
    # script can check that mapped genes sit on corresponding chromosomes.
    def export_proteins
      genome = Genome.find_by!(accession_number: ACCESSION)
      path = @root.join("build/refseq_proteins.fa")
      FileUtils.mkdir_p(path.dirname)
      count = 0
      File.open(path, "w") do |fasta|
        genome.genes.where.not(gene_id: nil).where.not(protein_sequence: [ nil, "" ]).where("start > 0")
              .order(:gene_id).pluck(:gene_id, :chromosome_accession, :start, :stop, :protein_sequence)
              .each do |gene_id, chromosome, start, stop, sequence|
          fasta.puts ">#{gene_id} #{chromosome}:#{start}-#{stop}", sequence.delete("*")
          count += 1
        end
      end
      raise Error, "#{ACCESSION} has no protein sequences to map against" if count.zero?

      path
    end

    # The script needs numpy and DIAMOND from the euglid conda environment,
    # which a non-interactive shell does not have on PATH.
    def python
      @python ||= tool("PEA_ATLAS_PYTHON", "python3")
    end

    def diamond
      sibling = File.join(File.dirname(python), "diamond")
      ENV["DIAMOND_PATH"].presence || (File.executable?(sibling) ? sibling : tool("DIAMOND_PATH", "diamond"))
    end

    def tool(variable, name)
      explicit = ENV[variable].presence
      return explicit if explicit && File.executable?(explicit)

      conda = (HtslibTools::FALLBACK_DIRS - %w[/usr/local/bin /usr/bin]).map { |dir| File.join(dir, name) }
      found = conda.find { |candidate| File.executable?(candidate) }
      found ||= `which #{name} 2>/dev/null`.strip.presence
      found or raise Error, "#{name} not found; set #{variable} to the euglid conda environment's #{name}"
    end
  end
end
