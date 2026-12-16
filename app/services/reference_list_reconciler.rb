# Compares the genomes table with a reference list exported from NCBI Datasets
# as TSV (one row per assembly) and decides what to do with every genome that
# is not on it. The columns read are "Assembly Accession", "Assembly Paired
# Assembly Accession" and "Organism Taxonomic ID".
#
# A genome is on the list when its accession or its paired accession matches
# either accession of a row. Otherwise it is retired (GenomeSuppression), with
# the list's assembly of the same accession family, or failing that the same
# taxon, recorded as its replacement. A complete genome whose replacement is not
# built yet is deferred instead: it stays live, marked superseded_by, and is
# retired when that build completes.
class ReferenceListReconciler
  REQUIRED_HEADER = "Assembly Accession".freeze
  PAIRED_HEADER   = "Assembly Paired Assembly Accession".freeze
  TAXID_HEADER    = "Organism Taxonomic ID".freeze

  Entry    = Struct.new(:accession, :paired, :taxid, keyword_init: true)
  Decision = Struct.new(:genome, :action, :reason, :superseded_by, keyword_init: true)
  # A list entry with no complete genome; `status` is its row's status, nil when it has none.
  Missing  = Struct.new(:entry, :status, keyword_init: true)
  Plan     = Struct.new(:entries, :kept, :decisions, :missing, :suppressed_on_list, keyword_init: true)

  # NCBI Datasets TSVs carry free-text columns with stray quotes, so this
  # splits on tabs rather than going through CSV.
  def self.read(path)
    lines = File.foreach(path, encoding: "bom|utf-8").map { |l| l.chomp.split("\t", -1) }
    header = lines.shift || []
    acc_i = header.index(REQUIRED_HEADER) or raise ArgumentError, "#{path} has no \"#{REQUIRED_HEADER}\" column"
    paired_i = header.index(PAIRED_HEADER)
    tax_i = header.index(TAXID_HEADER)
    lines.filter_map do |cols|
      acc = cols[acc_i].to_s.strip
      next if acc.empty?

      Entry.new(accession: acc, paired: (cols[paired_i].to_s.strip.presence if paired_i),
                taxid: (cols[tax_i].to_s.strip.presence if tax_i))
    end
  end

  def initialize(entries, genomes: Genome.all)
    @entries = entries
    @genomes = genomes.select(:id, :accession_number, :paired_accession, :status, :organism_id, :superseded_by)
                      .order(:accession_number).to_a
  end

  def plan
    on_list = @entries.flat_map { |e| [ e.accession, e.paired ] }.compact.to_set
    by_family = {}
    by_taxid = {}
    @entries.each do |e|
      [ e.accession, e.paired ].compact.each { |a| by_family[family(a)] ||= e.accession }
      by_taxid[e.taxid] ||= e.accession if e.taxid
    end
    complete = @genomes.select { |g| g.status == "complete" }
                       .flat_map { |g| [ g.accession_number, g.paired_accession ] }.compact.to_set

    kept = []
    decisions = []
    suppressed_on_list = []
    @genomes.each do |g|
      listed = on_list.include?(g.accession_number) || (g.paired_accession.present? && on_list.include?(g.paired_accession))
      if g.status == GenomeSuppression::STATUS
        suppressed_on_list << g if listed
      elsif listed
        kept << g
      else
        decisions << decide(g, by_family, by_taxid, complete)
      end
    end

    status_of = {}
    @genomes.each do |g|
      [ g.accession_number, g.paired_accession ].compact.each { |a| status_of[a] = g.status }
    end
    missing = @entries.filter_map do |e|
      status = status_of[e.accession] || (status_of[e.paired] if e.paired)
      Missing.new(entry: e, status: status) unless status == "complete"
    end

    Plan.new(entries: @entries, kept: kept, decisions: decisions, missing: missing,
             suppressed_on_list: suppressed_on_list)
  end

  private

  def decide(genome, by_family, by_taxid, complete)
    newer = by_family[family(genome.accession_number)] ||
            (by_family[family(genome.paired_accession)] if genome.paired_accession.present?)
    reason = newer ? "Older version of #{newer}" : nil
    if newer.nil? && (newer = by_taxid[genome.organism_id.to_s])
      reason = "Replaced by #{newer} (same taxon)"
    end
    reason ||= "Not on the reference list"

    action = genome.status == "complete" && newer && !complete.include?(newer) ? :defer : :suppress
    Decision.new(genome: genome, action: action, reason: reason, superseded_by: newer)
  end

  # GCF_000001405.40 and GCA_000001405.29 name the same assembly family.
  def family(accession)
    accession.to_s.sub(/\AGC[AF]_/, "").split(".").first
  end
end
