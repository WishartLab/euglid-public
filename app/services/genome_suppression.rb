require "csv"
require "fileutils"

# Retires a genome without deleting it. Its folder moves from the genomes tree
# to the same group subfolder of a sibling `genomes-suppressed` tree, the stored
# file paths follow it, and its status becomes `suppressed`. The row, its
# chromosomes and its genes stay, so `restore!` can put everything back.
#
# Every move is appended to `manifest.tsv` at the top of the suppressed tree;
# `restore!` reads it for the folder and the status to return to.
#
# Suppressed genomes drop out of everything that lists `complete` genomes (the
# site, the FASTA reference catalogue) and are refused by autocomplete, the
# reference build form and the bulk build tasks. A direct link still opens.
class GenomeSuppression
  STATUS = "suppressed"
  PATH_COLUMNS = %i[cgview_json_path similarity_tsv_path sourmash_signature_path proteome_signature_path
                    reference_fasta_path reference_fai_path].freeze
  MANIFEST_HEADERS = %w[at action accession previous_status reason superseded_by from to].freeze

  def self.default
    root = ENV["GENOMES_DIR"].presence || Rails.root.join("data", "genomes").to_s
    new(genomes_root: root, suppressed_root: ENV["SUPPRESSED_GENOMES_DIR"].presence)
  end

  # Retires every complete genome waiting on `replacement`. Called right after
  # a build marks `replacement` complete; logs and carries on rather than
  # raising, so a failed move never fails the build that triggered it.
  def self.retire_superseded_by(replacement)
    Genome.where(superseded_by: replacement.accession_number, status: "complete").find_each do |old|
      default.suppress!(old, reason: "Replaced by #{replacement.accession_number}")
    rescue => e
      Rails.logger.warn("[GenomeSuppression] could not retire #{old.accession_number}: #{e.class}: #{e.message}")
    end
  end

  attr_reader :genomes_root, :suppressed_root

  def initialize(genomes_root:, suppressed_root: nil)
    @genomes_root = genomes_root.to_s.chomp("/")
    real = File.exist?(@genomes_root) ? File.realpath(@genomes_root) : @genomes_root
    # Stored paths use either the configured root or the directory it links
    # to (production's GENOMES_DIR is a symlink), so both count as the tree.
    @root_aliases = [ @genomes_root, real ].uniq
    @suppressed_root = (suppressed_root.presence || File.join(File.dirname(real), "genomes-suppressed")).to_s.chomp("/")
  end

  # This genome's folders, relative to the genomes tree: "plants/GCF_x" or
  # "GCF_x". Found from the stored paths and from what is on disk.
  def folders(genome)
    acc = genome.accession_number
    from_paths = PATH_COLUMNS.filter_map { |col| folder_in(genome[col], acc) }
    on_disk = [ File.join(@genomes_root, "*", acc), File.join(@genomes_root, acc) ]
      .flat_map { |pattern| Dir.glob(pattern) }
      .select { |dir| File.directory?(dir) }
      .map { |dir| dir.delete_prefix("#{@genomes_root}/") }
    (from_paths + on_disk).uniq.select { |rel| File.directory?(File.join(@genomes_root, rel)) }
  end

  def suppress!(genome, reason:, superseded_by: genome.superseded_by)
    raise ArgumentError, "#{genome.accession_number} is already suppressed" if genome.status == STATUS

    previous = genome.status
    moves = folders(genome).map { |rel| [ File.join(@genomes_root, rel), File.join(@suppressed_root, rel) ] }
    move_all!(moves) do
      genome.update!(rebased_paths(genome, @root_aliases, @suppressed_root).merge(
        status: STATUS, message: reason, superseded_by: superseded_by, suppressed_at: Time.current
      ))
    end
    log!("suppress", genome, previous, reason, superseded_by, moves)
    moves.size
  end

  def restore!(genome)
    raise ArgumentError, "#{genome.accession_number} is not suppressed" unless genome.status == STATUS

    entries = last_suppression(genome.accession_number)
    raise ArgumentError, "#{genome.accession_number} has no entry in #{manifest_path}" if entries.empty?

    previous = entries.first["previous_status"].presence || "reference"
    moves = entries.filter_map { |e| [ e["to"], e["from"] ] if e["from"].present? }
    move_all!(moves) do
      genome.update!(rebased_paths(genome, [ @suppressed_root ], @genomes_root).merge(
        status: previous, superseded_by: nil, suppressed_at: nil
      ))
    end
    log!("restore", genome, STATUS, "restored", nil, moves)
    previous
  end

  def manifest_path
    File.join(@suppressed_root, "manifest.tsv")
  end

  private

  def folder_in(path, accession)
    return if path.blank?

    root = @root_aliases.find { |r| path.start_with?("#{r}/") }
    return unless root

    parts = path.delete_prefix("#{root}/").split("/")
    idx = parts.index(accession)
    parts[0..idx].join("/") if idx && idx <= 1 && parts[0..idx].none?("..")
  end

  # Moves each folder, runs the block, and moves everything back if any step
  # fails, so the row and the disk never disagree.
  def move_all!(moves)
    moves.each { |_, to| raise ArgumentError, "#{to} already exists" if File.exist?(to) }
    done = []
    moves.each do |from, to|
      FileUtils.mkdir_p(File.dirname(to))
      FileUtils.mv(from, to)
      done << [ from, to ]
    end
    Genome.transaction { yield }
  rescue
    done&.reverse_each { |from, to| FileUtils.mv(to, from) if File.exist?(to) && !File.exist?(from) }
    raise
  end

  def rebased_paths(genome, from_roots, to_root)
    PATH_COLUMNS.each_with_object({}) do |col, changes|
      path = genome[col]
      root = path.present? && from_roots.find { |r| path.start_with?("#{r}/") }
      changes[col] = File.join(to_root, path.delete_prefix("#{root}/")) if root
    end
  end

  def log!(action, genome, previous, reason, superseded_by, moves)
    FileUtils.mkdir_p(@suppressed_root)
    fresh = !File.exist?(manifest_path)
    rows = moves.presence || [ [ nil, nil ] ]
    at = Time.current.iso8601(6)
    File.open(manifest_path, "a") do |f|
      f.write(MANIFEST_HEADERS.to_csv(col_sep: "\t")) if fresh
      rows.each do |from, to|
        f.write([ at, action, genome.accession_number, previous,
                  reason, superseded_by, from, to ].to_csv(col_sep: "\t"))
      end
    end
  end

  # The manifest rows of the most recent suppression of `accession`.
  def last_suppression(accession)
    return [] unless File.exist?(manifest_path)

    rows = CSV.read(manifest_path, col_sep: "\t", headers: true).select { |r| r["accession"] == accession }
    last_at = rows.reverse.find { |r| r["action"] == "suppress" }&.fetch("at")
    rows.select { |r| r["action"] == "suppress" && r["at"] == last_at }
  end
end
