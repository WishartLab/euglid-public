require "fileutils"
require "net/http"
require "uri"
require "zlib"

# Fetches & ingests TF→target regulatory interactions: curated ones from
# TFLink small-scale, TRRUST v2 and YEASTRACT+, and genome-wide binding from
# TFLink large-scale. Each task is idempotent; re-running upserts.
namespace :regulatory do
  desc "Install the pinned ENCODE4 GRCh38 registry and three biosamples as indexed local artifacts"
  task install_elements: :environment do
    manifest = RegulatoryData::ElementInstaller.new.run!
    puts "ENCODE4 ready: #{manifest['sources'].length} sources at #{RegulatoryData::Elements.root}"
  end

  REGULATORY_DIR = Rails.root.join("tmp/regulatory")

  TFLINK_ORGANISMS = {
    "human"       => "Homo_sapiens",
    "mouse"       => "Mus_musculus",
    "yeast"       => "Saccharomyces_cerevisiae",
    "rat"         => "Rattus_norvegicus",
    "fly"         => "Drosophila_melanogaster",
    "worm"        => "Caenorhabditis_elegans",
    "arabidopsis" => "Arabidopsis_thaliana"
  }.freeze

  # Small-scale (curated) simple-format files.
  TFLINK_URL_TEMPLATE =
    "https://cdn.netbiol.org/tflink/download_files/" \
    "TFLink_%s_interactions_SS_simpleFormat_v1.0.tsv".freeze

  # Large-scale (genome-wide binding, mostly ChIP-seq via GTRD) files, for the
  # species whose curated small-scale set is thin or empty. Human and mouse are
  # left out: their curated sets are large and their large-scale files are not.
  TFLINK_LS_ORGANISMS = {
    "zebrafish" => "Danio_rerio",
    "fly"       => "Drosophila_melanogaster",
    "worm"      => "Caenorhabditis_elegans",
    "rat"       => "Rattus_norvegicus"
  }.freeze

  TFLINK_LS_URL_TEMPLATE =
    "https://cdn.netbiol.org/tflink/download_files/" \
    "TFLink_%s_interactions_LS_simpleFormat_v1.0.tsv".freeze

  # YEASTRACT+ dates its flat file (…-S288c-2026-10-28.tsv.gz), so the link is
  # read from the download page. It is saved as yeastract/yeast.tsv.gz, with
  # the dated name it came from beside it.
  YEASTRACT_PAGE = "https://yeastract-plus.org/yeastract/scerevisiae/download.php".freeze
  YEASTRACT_FILE = /Yeastract-Regulations-Saccharomyces_cerevisiae_S288c-\d{4}-\d{2}-\d{2}\.tsv\.gz/

  # CollecTRI as OmniPath serves it. Mouse and rat are the human network
  # carried across by orthology (CollectriAdapter labels them so).
  COLLECTRI_ORGANISMS = { "human" => 9606, "mouse" => 10090, "rat" => 10116 }.freeze
  COLLECTRI_URL_TEMPLATE =
    "https://omnipathdb.org/interactions?datasets=collectri&genesymbols=yes&organisms=%d" \
    "&fields=sources,references,extra_attrs,ncbi_tax_id".freeze

  # Gene Ontology annotations whose extension names the regulated gene
  # (GoAdapter), with NCBI's gene_info to map model-organism IDs to NCBI Gene
  # IDs. Human GOA names genes by UniProtKB, which the genes table carries.
  GO_SPECIES = {
    "human"     => [ "goa_human", nil ],
    "mouse"     => [ "mgi",  "Mammalia/Mus_musculus" ],
    "rat"       => [ "rgd",  "Mammalia/Rattus_norvegicus" ],
    "fly"       => [ "fb",   "Invertebrates/Drosophila_melanogaster" ],
    "worm"      => [ "wb",   "Invertebrates/Caenorhabditis_elegans" ],
    "yeast"     => [ "sgd",  "Fungi/Saccharomyces_cerevisiae" ],
    "zebrafish" => [ "zfin", "Non-mammalian_vertebrates/Danio_rerio" ]
  }.freeze
  GO_GAF_URL = "https://current.geneontology.org/annotations/%s.gaf.gz".freeze
  GO_OBO_URL = "https://purl.obolibrary.org/obo/go/go-basic.obo".freeze
  GENE_INFO_URL = "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/%s.gene_info.gz".freeze

  UNIPROT_PROTEOMES = { "human" => "HUMAN", "mouse" => "MOUSE", "rat" => "RAT" }.freeze
  UNIPROT_IDMAPPING_URL = "https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/" \
                          "idmapping/by_organism/%s_%d_idmapping_selected.tab.gz".freeze

  # Factor data for the gene view: JASPAR's SQLite release (motifs, TF class
  # and family) and TFLink's binding-site GFF3 for the species whose sites are
  # on our assemblies' builds (hg38, dm6, ce11).
  JASPAR_URL = "https://jaspar.elixir.no/download/database/JASPAR2026.sqlite".freeze
  TFLINK_SITES = {
    "human" => "Homo_sapiens_bindingSites_SS",
    "mouse" => "Mus_musculus_bindingSites_All",
    "fly"   => "Drosophila_melanogaster_bindingSites_All",
    "worm"  => "Caenorhabditis_elegans_bindingSites_All"
  }.freeze
  # Sites on another build than EUGLID's reference, lifted with CrossMap
  # (RegulatoryData::Liftover) before import: TFLink's mouse sites are mm10.
  TFLINK_SITE_CHAINS = { "mouse" => "https://hgdownload.soe.ucsc.edu/goldenPath/mm10/liftOver/mm10ToMm39.over.chain.gz" }.freeze
  TFLINK_SITES_URL = "https://cdn.netbiol.org/tflink/download_files/TFLink_%s_annotation_v1.0.gff3".freeze

  # GTRD target genes (promoter -1000/+100), one file per factor, for species
  # no other source covers; the archive GTRD offers is truncated on its
  # server, so the files are fetched one by one from the folder listing.
  GTRD_SPECIES = { "arabidopsis" => [ "Arabidopsis thaliana", "ARATH", 3702 ],
                   "pombe" => [ "Schizosaccharomyces pombe", "SCHPO", 284812 ] }.freeze
  GTRD_URL = "https://gtrd.biouml.org/downloads/current/intervals/target_genes/%s/genes%%20promoter%%5b-1000,+100%%5d/".freeze

  # CIS-BP 3.10 species archives (TF_Information.txt and pwms_all_motifs/):
  # a DNA-binding-domain family for every factor, and motifs for factors
  # JASPAR has none for (RegulatoryData::CisbpImporter). CIS-BP builds an
  # archive on request; the form post answers with a link to it. Pea is left
  # out: CIS-BP lists 5 pea factors, by UniProt entry name.
  CISBP_SPECIES = {
    "human" => "Homo_sapiens", "mouse" => "Mus_musculus", "rat" => "Rattus_norvegicus",
    "zebrafish" => "Danio_rerio", "fly" => "Drosophila_melanogaster", "worm" => "Caenorhabditis_elegans",
    "yeast" => "Saccharomyces_cerevisiae", "pombe" => "Schizosaccharomyces_pombe",
    "arabidopsis" => "Arabidopsis_thaliana"
  }.freeze
  CISBP_ARCHIVE_URL = "https://cisbp.ccbr.utoronto.ca/bulk_archive.php".freeze

  TRRUST_URLS = {
    "human" => "https://www.grnpedia.org/trrust/data/trrust_rawdata.human.tsv",
    "mouse" => "https://www.grnpedia.org/trrust/data/trrust_rawdata.mouse.tsv"
  }.freeze

  desc "Download / refresh regulatory source TSVs into tmp/regulatory/. [FORCE=1]"
  task ingest_sources: :environment do
    force = ENV["FORCE"].to_s == "1"

    %w[tflink tflink_ls trrust yeastract collectri go jaspar tflink_sites gtrd cisbp].each do |sub|
      FileUtils.mkdir_p(REGULATORY_DIR.join(sub))
    end

    TFLINK_ORGANISMS.each do |key, organism|
      url  = format(TFLINK_URL_TEMPLATE, organism)
      dest = REGULATORY_DIR.join("tflink/#{key}.tsv")
      RegulatoryRakeHelpers.download_if_missing(url, dest, force: force, label: "TFLink/#{key}")
    end

    TFLINK_LS_ORGANISMS.each do |key, organism|
      url  = format(TFLINK_LS_URL_TEMPLATE, organism)
      dest = REGULATORY_DIR.join("tflink_ls/#{key}.tsv")
      RegulatoryRakeHelpers.download_if_missing(url, dest, force: force, label: "TFLink large-scale/#{key}")
    end

    COLLECTRI_ORGANISMS.each do |key, taxid|
      url  = format(COLLECTRI_URL_TEMPLATE, taxid)
      dest = REGULATORY_DIR.join("collectri/#{key}.tsv")
      RegulatoryRakeHelpers.download_if_missing(url, dest, force: force, label: "CollecTRI/#{key}")
      # UniProt accession => NCBI Gene ID, for rows OmniPath gives no symbol.
      RegulatoryRakeHelpers.download_if_missing(format(UNIPROT_IDMAPPING_URL, UNIPROT_PROTEOMES.fetch(key), taxid),
                                                REGULATORY_DIR.join("collectri/#{key}.idmapping.tab.gz"),
                                                force: force, label: "UniProt ID mapping/#{key}")
    end

    RegulatoryRakeHelpers.download_if_missing(GO_OBO_URL, REGULATORY_DIR.join("go/go-basic.obo"), force: force, label: "GO ontology")
    GO_SPECIES.each do |key, (gaf, gene_info)|
      RegulatoryRakeHelpers.download_if_missing(format(GO_GAF_URL, gaf), REGULATORY_DIR.join("go/#{key}.gaf.gz"),
                                                force: force, label: "GO/#{key}")
      next unless gene_info

      RegulatoryRakeHelpers.download_if_missing(format(GENE_INFO_URL, gene_info), REGULATORY_DIR.join("go/#{key}.gene_info.gz"),
                                                force: force, label: "NCBI gene_info/#{key}")
    end

    RegulatoryRakeHelpers.download_if_missing(JASPAR_URL, REGULATORY_DIR.join("jaspar/JASPAR2026.sqlite"),
                                              force: force, label: "JASPAR 2026")
    TFLINK_SITES.each do |key, name|
      RegulatoryRakeHelpers.download_if_missing(format(TFLINK_SITES_URL, name), REGULATORY_DIR.join("tflink_sites/#{key}.gff3"),
                                                force: force, label: "TFLink binding sites/#{key}")
    end
    TFLINK_SITE_CHAINS.each do |key, url|
      RegulatoryRakeHelpers.download_if_missing(url, REGULATORY_DIR.join("tflink_sites/#{key}.chain.gz"),
                                                force: force, label: "UCSC liftOver chain/#{key}")
    end

    GTRD_SPECIES.each do |key, (species, proteome, taxid)|
      dir = REGULATORY_DIR.join("gtrd", key)
      FileUtils.mkdir_p(dir)
      base = format(GTRD_URL, species.gsub(" ", "%20"))
      listing = RegulatoryRakeHelpers.http_get(base, &:read_body)
      names = listing.scan(/href="([A-Z0-9][A-Z0-9-]*\.txt)"/).flatten.uniq
      raise "no factor files listed at #{base}" if names.empty?

      failed = names.reject do |name|
        dest = dir.join(name)
        next true if dest.file? && dest.size.positive? && !force

        RegulatoryRakeHelpers.download_if_missing(base + name, dest, force: true, label: "GTRD/#{key}/#{name}", quiet: true)
        dest.file? && File.read(dest, 3) == "ID\t"
      end
      puts "  GTRD/#{key}: #{names.size - failed.size} of #{names.size} factor files#{failed.any? ? "; failed: #{failed.join(', ')} (rerun to retry)" : ''}"
      RegulatoryRakeHelpers.download_if_missing(format(UNIPROT_IDMAPPING_URL, proteome, taxid), REGULATORY_DIR.join("gtrd/#{key}.idmapping.tab.gz"),
                                                force: force, label: "UniProt ID mapping/#{key}")
    rescue => e
      warn "  GTRD/#{key}: FAILED #{e.class}: #{e.message}"
    end

    CISBP_SPECIES.each do |key, species|
      dest = REGULATORY_DIR.join("cisbp/#{key}.zip")
      if dest.file? && !force
        puts "  CIS-BP/#{key}: cached (#{dest.size} bytes)"
        next
      end

      url = RegulatoryRakeHelpers.cisbp_archive_url(CISBP_ARCHIVE_URL, species)
      RegulatoryRakeHelpers.download_if_missing(url, dest, force: true, label: "CIS-BP/#{key}")
    rescue => e
      warn "  CIS-BP/#{key}: FAILED #{e.class}: #{e.message}"
    end

    TRRUST_URLS.each do |species, url|
      dest = REGULATORY_DIR.join("trrust/#{species}.tsv")
      RegulatoryRakeHelpers.download_if_missing(url, dest, force: force, label: "TRRUST/#{species}")
    end

    yeast = REGULATORY_DIR.join("yeastract/yeast.tsv.gz")
    source = Pathname.new("#{yeast}.source")
    if yeast.file? && !force
      puts "  YEASTRACT+/yeast: cached (#{source.file? ? source.read.strip : 'source not recorded'})"
    else
      begin
        name = Net::HTTP.get(URI(YEASTRACT_PAGE))[YEASTRACT_FILE]
        raise "no S288c flat file listed on #{YEASTRACT_PAGE}" unless name

        # Replace the cached file only with a complete download.
        part = Pathname.new("#{yeast}.part")
        part.delete if part.exist?
        RegulatoryRakeHelpers.download_if_missing("https://yeastract-plus.org/#{name}", part, force: true, label: "YEASTRACT+/yeast")
        raise "download failed" unless part.file?

        rows = Zlib::GzipReader.open(part) { |gz| gz.each_line.count } - 1
        File.rename(part, yeast)
        source.write("#{name}\n")
        puts "  YEASTRACT+/yeast: #{rows} rows from #{name}"
      rescue => e
        warn "  YEASTRACT+/yeast: FAILED #{e.class}: #{e.message}"
      end
    end
  end

  desc "Build the inferred garden pea source from the pea transcriptomic atlas into tmp/regulatory/pea_atlas/. [THREADS=4]"
  task build_pea_atlas: :environment do
    summary = RegulatoryData::PeaAtlasBuilder.new(threads: ENV.fetch("THREADS", 4)).run!
    coexpression = summary.fetch("coexpression")
    puts "  atlas genes:   #{summary.fetch('atlas_genes').sort.map { |k, v| "#{k}=#{v}" }.join(', ')}"
    puts "  catalogue TFs: #{summary.fetch('catalogue_tfs').sort.map { |k, v| "#{k}=#{v}" }.join(', ')}"
    puts "  scored #{coexpression['tfs_scored']} TFs x #{coexpression['genes_scored']} genes " \
         "(#{coexpression['conditions']} conditions, #{coexpression['studies']} studies)"
    puts "  #{coexpression['links']} links from #{coexpression['tfs_with_links']} TFs -> #{REGULATORY_DIR.join('pea_atlas/pea.tsv')}"
    puts "Next: bundle exec rake regulatory:backfill_genome ACCESSION=#{RegulatoryData::PeaAtlasBuilder::ACCESSION}"
  end

  desc "Backfill gene_interactions for one genome: ACCESSION=GCF_..."
  task backfill_genome: :environment do
    accession = ENV["ACCESSION"] || abort("Missing ACCESSION=")
    genome    = Genome.find_by!(accession_number: accession)
    stats     = RegulatoryData::Ingester.new(genome: genome, replace: ENV["REPLACE"] == "1").run!
    RegulatoryRakeHelpers.print_stats(accession, stats)
  end

  desc "Backfill regulatory edges for every genome. [LIMIT=n FORCE=1]"
  task backfill_all: :environment do
    force = ENV["FORCE"].to_s == "1"
    limit = ENV["LIMIT"]&.to_i

    scope = Genome.where(status: "complete").order(:accession_number)
    unless force
      scope = scope.where.not(
        id: GeneInteraction.select(:genome_id).distinct
      )
    end
    scope = scope.limit(limit) if limit

    total = scope.count
    puts "Backfilling regulatory data for #{total} genome(s)#{force ? ' (force=on)' : ''}"

    processed = ok = failed = 0
    scope.find_each do |genome|
      processed += 1
      print "[#{processed}/#{total}] #{genome.accession_number} ... "

      begin
        stats = RegulatoryData::Ingester.new(genome: genome).run!
        ok += 1
        if stats.organism_matched == false
          puts "skipped (no regulatory source for taxid=#{genome.organism_id.inspect})"
        else
          puts "+#{stats.inserted} edges (unresolved=#{stats.unresolved_source + stats.unresolved_target})"
        end
      rescue => e
        failed += 1
        puts "FAILED: #{e.class}: #{e.message}"
      end
    end

    puts "---"
    puts "Total: #{total}, ok: #{ok}, failed: #{failed}"
  end

  desc "Import JASPAR motifs, CIS-BP families and motifs, and TFLink binding sites for genomes with a regulation source [ACCESSION=GCF_...]"
  task factors: :environment do
    jaspar = REGULATORY_DIR.join("jaspar/JASPAR2026.sqlite")
    scope = Genome.where(status: "complete")
    scope = scope.where(accession_number: ENV["ACCESSION"]) if ENV["ACCESSION"].present?
    failed = 0
    scope.find_each do |genome|
      keys = RegulatoryData::SourceCatalog.keys_for_taxid(genome.organism_id)
      next if keys.empty?

      if File.file?(jaspar)
        m = RegulatoryData::MotifImporter.new(genome: genome, sqlite_path: jaspar).run!
        puts "#{genome.accession_number} (#{keys.join(', ')}): #{m.motifs} JASPAR motifs on #{m.genes} genes " \
             "(#{m.by_species} from this species, #{m.by_group} from its taxon group)"
      end
      if (key = keys.find { |k| REGULATORY_DIR.join("cisbp/#{k}.zip").file? })
        c = RegulatoryData::CisbpImporter.new(genome: genome, archive_path: REGULATORY_DIR.join("cisbp/#{key}.zip"),
                                              locus_prefix: RegulatoryData::SourceCatalog.locus_prefix_for(key)).run!
        puts "#{genome.accession_number}: CIS-BP families for #{c.families} of #{c.factors} factors; " \
             "#{c.motifs} motifs for factors JASPAR has none for (#{c.direct} measured, #{c.inferred} inferred)"
      end
      sites = keys.filter_map do |k|
        gff = REGULATORY_DIR.join("tflink_sites/#{k}.gff3")
        next unless gff.file?

        chain = REGULATORY_DIR.join("tflink_sites/#{k}.chain.gz")
        TFLINK_SITE_CHAINS.key?(k) ? RegulatoryData::Liftover.gff(gff, chain, REGULATORY_DIR.join("tflink_sites/#{k}.lifted.gff3")) : gff
      end
      next if sites.empty?

      s = RegulatoryData::BindingSiteImporter.new(genome: genome, gff_paths: sites).run!
      puts "#{genome.accession_number}: #{s.sites} TFLink binding sites of #{s.factors} factors " \
           "(skipped: #{s.unknown_chromosome} on other chromosomes, #{s.unknown_factor} of unknown factors)"
    rescue => e
      # One genome's failure (CrossMap or sqlite3 missing, say) leaves the others to run.
      failed += 1
      warn "#{genome.accession_number}: FAILED #{e.class}: #{e.message}"
    end
    abort "#{failed} genome(s) failed" if failed.positive?
  end

  desc "GO processes shared by each factor's targets (goatools) [ACCESSION=GCF_... THREADS=4; GO_ENRICHMENT_PYTHON required]"
  task go_terms: :environment do
    obo = REGULATORY_DIR.join("go/go-basic.obo")
    threads = ENV.fetch("THREADS", 4)
    scope = Genome.where(status: "complete").where(id: GeneInteraction.select(:genome_id).distinct)
    scope = scope.where(accession_number: ENV["ACCESSION"]) if ENV["ACCESSION"].present?
    failed = 0
    scope.find_each do |genome|
      started = Time.current
      s = RegulatoryData::GoEnrichment.new(genome: genome, obo: obo, threads: threads).run!
      puts "#{genome.accession_number}: #{s.terms} enriched GO processes for #{s.factors} factors " \
           "(#{s.links} links, #{s.annotated_genes} annotated genes, #{(Time.current - started).round} s)"
    rescue => e
      failed += 1
      warn "#{genome.accession_number}: FAILED #{e.class}: #{e.message}"
    end
    abort "#{failed} genome(s) failed" if failed.positive?
  end

  desc "Print per-genome interaction counts and per-source breakdown"
  task status: :environment do
    counts  = GeneInteraction.group(:genome_id, :source_db).count
    grouped = counts.each_with_object(Hash.new { |h, k| h[k] = {} }) do |((gid, src), n), h|
      h[gid][src] = n
    end

    if grouped.empty?
      puts "No gene_interactions rows. Run `rake regulatory:backfill_genome ACCESSION=...`."
      next
    end

    Genome.where(id: grouped.keys).order(:accession_number).each do |genome|
      total   = grouped[genome.id].values.sum
      sources = grouped[genome.id].sort.map { |k, v| "#{k}=#{v}" }.join(", ")
      puts "  #{genome.accession_number}  total=#{total}  (#{sources})"
    end
  end
end

# Top-level helper module so namespace tasks stay clean and helpers don't leak
# into the global namespace (genomes.rake does the same with add_reference_genome!).
module RegulatoryRakeHelpers
  module_function

  MAX_REDIRECTS = 5

  # GET `url`, following redirects, and yield the final 200 response; any other
  # status raises. Sources do redirect: purl.obolibrary.org sends the GO
  # ontology to geneontology.org, and GTRD sends https to http on port 8888
  # with raw brackets in the path, which URI() rejects until they are escaped.
  def http_get(url, redirects: MAX_REDIRECTS)
    uri = URI(url)
    location = nil
    result = nil
    Net::HTTP.start(uri.host, uri.port, use_ssl: uri.scheme == "https", read_timeout: 300) do |http|
      http.request_get(uri.request_uri) do |response|
        if response.is_a?(Net::HTTPRedirection) && response["location"].present?
          location = response["location"]
        elsif response.code.to_i == 200
          result = yield response
        else
          raise "HTTP #{response.code} from #{url}"
        end
      end
    end
    return result unless location
    raise "more than #{MAX_REDIRECTS} redirects from #{url}" if redirects.zero?

    escaped = location.gsub(/[\[\] ]/) { |c| format("%%%02X", c.ord) }
    http_get(URI.join(uri, escaped).to_s, redirects: redirects - 1) { |response| yield response }
  end

  # Downloads to `<dest>.part` and renames on success, so an interrupted or
  # failed download never leaves a file that a later run takes as cached.
  # The URL of a CIS-BP species archive, which CIS-BP builds when asked: the
  # form post answers with a page linking to the zip.
  def cisbp_archive_url(form_url, species)
    uri = URI(form_url)
    request = Net::HTTP::Post.new(uri)
    request.set_form([ [ "selSpec", species ], [ "Spec[]", "TF_Information" ], [ "Spec[]", "PWMs" ],
                       [ "submit", "Download Species Archive!" ] ], "application/x-www-form-urlencoded")
    response = Net::HTTP.start(uri.host, uri.port, use_ssl: uri.scheme == "https", read_timeout: 600) { |http| http.request(request) }
    raise "HTTP #{response.code} from #{form_url}" unless response.code.to_i == 200

    link = response.body[%r{href="(tmp/[^"]+\.zip)"}, 1]
    raise "CIS-BP built no archive for #{species}" unless link

    URI.join(uri, link.gsub(/[ :]/) { |c| format("%%%02X", c.ord) }).to_s
  end

  def download_if_missing(url, dest, force:, label:, quiet: false)
    if File.exist?(dest) && !force
      puts "  #{label}: cached (#{File.size(dest)} bytes)"
      return
    end

    puts "  #{label}: fetching #{url}" unless quiet
    part = "#{dest}.part"
    http_get(url) do |response|
      File.open(part, "wb") { |io| response.read_body { |chunk| io.write(chunk) } }
    end
    File.rename(part, dest)
    puts "  #{label}: saved #{File.size(dest)} bytes -> #{File.basename(dest)}" unless quiet
  rescue => e
    FileUtils.rm_f(part) if part
    warn "  #{label}: FAILED #{e.class}: #{e.message}"
  end

  def print_stats(accession, stats)
    if stats.organism_matched == false
      puts "  [#{accession}] skipped: no regulatory source matches this organism " \
           "(source_keys=#{stats.source_keys.inspect})"
      return
    end

    puts "  [#{accession}] inserted=#{stats.inserted} " \
         "skipped_low=#{stats.low_confidence} " \
         "unresolved_src=#{stats.unresolved_source} " \
         "unresolved_tgt=#{stats.unresolved_target} " \
         "self_loops=#{stats.self_loops}"
    puts "    backup: #{stats.backup_path}" if stats.backup_path
    puts "    per-source: #{stats.per_source.inspect}" unless stats.per_source.empty?
  end
end
