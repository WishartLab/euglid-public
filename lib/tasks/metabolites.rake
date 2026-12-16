# Metabolite / Metabolome import tasks.
# Ported from genomes/management/commands/metabolites.py,
# add_metabolites.py, and add_metabolome.py.

require "csv"

namespace :metabolites do
  NORMALIZE = ->(v) {
    value = v&.to_s&.strip
    value.nil? || value.empty? || value == "NULL" ? nil : value
  }
  SPLIT_MULTI = ->(v) {
    cleaned = NORMALIZE.call(v)
    cleaned ? cleaned.split(";").map(&:strip).reject(&:empty?) : []
  }

  
  
  desc "Import metabolites from TSV"
  task import: :environment do
    tsv_path = ENV["TSV"] || "data/euglid_metabolites.tsv"

    created = updated = skipped = 0
    batch = []
    last_euklid_number = Metabolite.where("euklid_id LIKE ?", "Eug%").pluck(:euklid_id).filter_map do |euklid_id|
      euklid_id.match(/\AEug(\d+)\z/)&.captures&.first&.to_i
    end.max || 0

    CSV.foreach(tsv_path, headers: true, col_sep: "\t", liberal_parsing: true) do |row|
      row = row.to_h.transform_values(&NORMALIZE)

      attrs = {
        hmdb_id:              row["hmdb_id"],
        name:                 row["name"],
        export:               1,
        description:          row["description"],
        cas:                  row["cas"],
        state:                row["state"],
        formula:              row["moldb_formula"],
        inchi:                row["moldb_inchi"],
        inchikey:             row["moldb_inchikey"],
        smiles:               row["moldb_smiles"],
        average_mass:         row["moldb_average_mass"],
        mono_mass:            row["moldb_mono_mass"],
        iupac:                row["traditional_iupac"],
        traditional_iupac:    row["traditional_iupac"],
        logp:                 row["moldb_logp"],
        pka:                  row["moldb_pka"],
        alogps_solubility:    row["moldb_alogps_solubility"],
        alogps_logp:          row["moldb_alogps_logp"],
        acceptor_count:       row["moldb_acceptor_count"],
        donor_count:          row["moldb_donor_count"],
        rotatable_bond_count: row["moldb_rotatable_bond_count"],
        polar_surface_area:   row["moldb_polar_surface_area"],
        refractivity:         row["moldb_refractivity"],
        polarizability:       row["moldb_polarizability"],
        formal_charge:        row["moldb_formal_charge"]&.to_i,
        physiological_charge: row["moldb_physiological_charge"],
        pka_strongest_acidic: row["moldb_pka_strongest_acidic"],
        pka_strongest_basic:  row["moldb_pka_strongest_basic"]
      }

      if attrs[:cas].nil? && attrs[:name].nil?
        skipped += 1
        next
      elsif attrs[:cas].nil?
        existing = Metabolite.find_by(hmdb_id: attrs[:hmdb_id]) || Metabolite.find_by(name: attrs[:name])
      elsif attrs[:name].nil?
        existing = Metabolite.find_by(hmdb_id: attrs[:hmdb_id])
      else
        existing = Metabolite.find_by(hmdb_id: attrs[:hmdb_id]) || Metabolite.find_by(cas: attrs[:cas]) || Metabolite.find_by(name: attrs[:name])
      end

      if existing
        existing.update!(attrs)
        updated += 1
        puts "Updated #{existing.name} (#{existing.hmdb_id})"
        next
      end

      last_euklid_number += 1
      batch << attrs.merge(
        euklid_id: format("Eug%06d", last_euklid_number),
        created_at: Time.current,
        updated_at: Time.current
      )
      if batch.size >= 500
        Metabolite.insert_all(batch)
        created += batch.size
        batch.clear
        puts "Created #{created} metabolites so far..."
      end
    end

    if batch.any?
      Metabolite.insert_all(batch)
      created += batch.size
    end

    puts "Metabolites: created=#{created}, updated=#{updated}, skipped=#{skipped}"
  end

  desc "Connect HMDB Metabolites to Homo Sapiens"
  task hmdb: :environment do
    tsv_path = ENV["TSV"] || "data/euglid_metabolites.tsv"
    genome = Genome.find_by(organism_id: 9606, status: "complete")
    abort "No complete Homo sapiens genome found (organism_id=9606)" unless genome

    created = 0
    CSV.foreach(tsv_path, headers: true, col_sep: "\t", liberal_parsing: true).each_slice(500) do |rows|
      hmdb_ids = rows.filter_map { |row| NORMALIZE.call(row["hmdb_id"]) }.uniq
      next if hmdb_ids.empty?

      metabolite_by_hmdb = {}
      Metabolite.where(hmdb_id: hmdb_ids).pluck(:hmdb_id, :id).each do |hmdb_id, id|
        metabolite_by_hmdb[hmdb_id] ||= id
      end
      metabolite_ids = metabolite_by_hmdb.values.uniq
      next if metabolite_ids.empty?

      existing_ids = Metabolome.where(genome_id: genome.id, metabolite_id: metabolite_ids).pluck(:metabolite_id).to_set
      now = Time.current
      batch = metabolite_ids.reject { |id| existing_ids.include?(id) }.map do |id|
        { genome_id: genome.id, metabolite_id: id, created_at: now, updated_at: now }
      end
      next if batch.empty?

      Metabolome.insert_all!(batch)
      created += batch.size
    end
    puts "Metabolomes created: #{created}"
  end

  desc "Connect Metabolites to Genes"
  task connect: :environment do
    tsv_path = ENV["TSV"] || "data/euglid_metabolite_genes.tsv"
    CSV.foreach(tsv_path, headers: true, col_sep: "\t", liberal_parsing: true) do |row|
      row = row.to_h.transform_values(&NORMALIZE)
      metabolite = Metabolite.find_by(hmdb_id: row["hmdb_id"])
      next unless metabolite
      genome = Genome.find_by(organism_id: 9606, status: "complete")
      next unless genome
      gene = Gene.find_by(uniprot_accession: row["uniprot_id"], genome_id: genome.id) || Gene.find_by(symbol: row["gene_name"], genome_id: genome.id)
      next unless gene

      gene_metabolite = GeneMetabolite.find_by(gene_id: gene.id, metabolite_id: metabolite.id)
      if gene_metabolite
        puts "GeneMetabolite already exists: gene=#{gene.symbol}, metabolite=#{metabolite.name}"
        next
      else
        GeneMetabolite.create!(gene_id: gene.id, metabolite_id: metabolite.id)
        puts "Created GeneMetabolite: gene=#{gene.symbol}, metabolite=#{metabolite.name}"
      end
    end
  end

  desc "Import gene metabolites for various species from TSV"
  task gene_metabolites: :environment do
    accession_path = "data/accessions.tsv"
    CSV.open(accession_path, "r", col_sep: "\t").each do |row|
      accession = row[0]
      if accession.nil? || accession.empty?
        abort("Missing ACCESSION=genome_accession")
      end
      tsv_path = "data/#{accession}_genes_rhea_chebi_flat.tsv"
      if !File.exist?(tsv_path)
        abort("TSV file not found: #{tsv_path}")
      end
      CSV.foreach(tsv_path, headers: true, col_sep: "\t", liberal_parsing: true) do |row|
        row = row.to_h.transform_values(&NORMALIZE)
        genome = Genome.find_by(accession_number: accession, status: "complete") || Genome.find_by(organism_id: row["organism_id"], status: "complete")
        if genome.nil?
          warn "Genome not found for accession=#{accession} or organism_id=#{row['organism_id']}"
          next
        end
        gene = Gene.find_by(protein_accession: row["protein_accession"], genome_id: genome.id) || Gene.find_by(symbol: row["gene_name"], genome_id: genome.id)
        if gene.nil?
          warn "Gene not found for protein_accession=#{row['protein_accession']} or gene_name=#{row['gene_name']} in genome_id=#{genome.id}"
          next
        end
        metabolite = Metabolite.find_by(chebi_id: row["chebi_id"])
        if metabolite.nil?
          warn "Metabolite not found for chebi_id=#{row['chebi_id']}"
          next
        end
        gene_metabolite = GeneMetabolite.find_by(gene_id: gene.id, metabolite_id: metabolite.id)
        if gene_metabolite
          puts "GeneMetabolite already exists: gene=#{gene.symbol}, metabolite=#{metabolite.name}"
          gene_metabolite.update!(rhea_id: row["rhea_id"]) if gene_metabolite.rhea_id.nil? && row["rhea_id"]
          next
        else
          GeneMetabolite.create!(gene_id: gene.id, metabolite_id: metabolite.id, rhea_id: row["rhea_id"])
          puts "Created GeneMetabolite: gene=#{gene.symbol}, metabolite=#{metabolite.name}, rhea_id=#{row['rhea_id']}"
        end
        if genome.present? && metabolite.present?
          metabolome = Metabolome.find_by(genome_id: genome.id, metabolite_id: metabolite.id)
          unless metabolome
            Metabolome.create!(genome_id: genome.id, metabolite_id: metabolite.id)
            puts "Created Metabolome: genome=#{genome.accession_number}, metabolite=#{metabolite.name}"
          end
        end
      end
    end
  end

  desc "Import Metabolites for each genome from TSV"
  task import_genome_metabolites: :environment do
    accession_path = "data/accessions.tsv"
    CSV.open(accession_path, "r", col_sep: "\t").each do |row|
      accession = row[0]
      if accession.nil? || accession.empty?
        abort("Missing ACCESSION=genome_accession")
      end
      tsv_path = "data/#{accession}_metabolites.tsv"
      if !File.exist?(tsv_path)
        abort("TSV file not found: #{tsv_path}")
      end
      CSV.foreach(tsv_path, headers: true, col_sep: "\t", liberal_parsing: true) do |row|
        row = row.to_h.transform_values(&NORMALIZE)
        if row['confidence'] == "VERY_LOW"
          warn "Skipping metabolite with VERY LOW confidence: common_name=#{row['common_name']}, genome_accession=#{accession}"
          next
        end
        genome = Genome.find_by(accession_number: accession, status: "complete") || Genome.find_by(organism_id: row["organism_id"], status: "complete")
        if genome.nil?
          warn "Genome not found for accession=#{accession} or organism_id=#{row['organism_id']}"
          next
        end
        metabolite = Metabolite.find_by(chebi_id: row["chebi_id"]) if !row["chebi_id"].nil? && !row["chebi_id"].empty?
        if metabolite.nil?
          puts "Metabolite not found for chebi_id=#{row['chebi_id']}"
          metabolite = Metabolite.find_by(name: row["common_name"]) if !row["common_name"].nil? && !row["common_name"].empty?
          if metabolite.nil?
            puts "Metabolite not found for name=#{row['common_name']}"
            next
          end
        end
        metabolome = Metabolome.find_by(genome_id: genome.id, metabolite_id: metabolite.id)
        if metabolome
          puts "Metabolome already exists: genome=#{genome.accession_number}, metabolite=#{metabolite.name}"
          next
        else
          Metabolome.create!(genome_id: genome.id, metabolite_id: metabolite.id)
          puts "Created Metabolome: genome=#{genome.accession_number}, metabolite=#{metabolite.name}"
        end
      end
    end
  end

  desc "Import Metabolome + GeneMetabolite rows from metabolomes CSV (uniprot_id,hmdb_id,...): CSV=/path"
  task import_metabolomes: :environment do
    csv_path = ENV["CSV"] || abort("Missing CSV=/path/to/metabolomes.csv")
    abort("Not found: #{csv_path}") unless File.exist?(csv_path)

    created_m = created_gm = skipped = 0
    m_seen  = Set.new
    gm_seen = Set.new
    m_batch  = []
    gm_batch = []

    CSV.foreach(csv_path, headers: true) do |row|
      row = row.to_h.transform_values(&NORMALIZE)
      uniprot_id = row["uniprot_id"]
      hmdb_id    = row["hmdb_id"]

      unless uniprot_id && hmdb_id
        skipped += 1
        next
      end

      gene = Gene.find_by(uniprot_accession: uniprot_id)
      unless gene
        warn "  gene not found: uniprot=#{uniprot_id}"
        skipped += 1
        next
      end

      metabolite = Metabolite.find_by(hmdb_id: hmdb_id)
      unless metabolite
        warn "  metabolite not found: hmdb=#{hmdb_id}"
        skipped += 1
        next
      end

      m_key = [ gene.genome_id, metabolite.id ]
      if m_seen.add?(m_key) && !Metabolome.exists?(genome_id: gene.genome_id, metabolite_id: metabolite.id)
        m_batch << {
          genome_id:     gene.genome_id,
          metabolite_id: metabolite.id,
          created_at:    Time.current,
          updated_at:    Time.current
        }
      end

      gm_key = [ gene.id, metabolite.id ]
      if gm_seen.add?(gm_key) && !GeneMetabolite.exists?(gene_id: gene.id, metabolite_id: metabolite.id)
        gm_batch << {
          gene_id:       gene.id,
          metabolite_id: metabolite.id,
          created_at:    Time.current,
          updated_at:    Time.current
        }
      end

      if m_batch.size >= 500
        Metabolome.insert_all(m_batch, returning: false)
        created_m += m_batch.size
        m_batch.clear
      end

      if gm_batch.size >= 500
        GeneMetabolite.insert_all(gm_batch, returning: false)
        created_gm += gm_batch.size
        gm_batch.clear
      end
    end

    if m_batch.any?
      Metabolome.insert_all(m_batch, returning: false)
      created_m += m_batch.size
    end
    if gm_batch.any?
      GeneMetabolite.insert_all(gm_batch, returning: false)
      created_gm += gm_batch.size
    end

    puts "Metabolomes: created=#{created_m}, GeneMetabolites: created=#{created_gm}, skipped=#{skipped}"
  end

  desc "Import Metabolome+GeneMetabolite from genes_rhea_chebi_flat TSV: TSV=/path"
  task join_rhea_chebi: :environment do
    tsv_path = ENV["TSV"] || abort("Missing TSV=/path/to/genes_rhea_chebi_flat.tsv")
    abort("Not found: #{tsv_path}") unless File.exist?(tsv_path)

    rows = []
    chebi_ids = Set.new

    CSV.foreach(tsv_path, headers: true, col_sep: "\t", liberal_parsing: true) do |row|
      row = row.to_h.transform_values(&NORMALIZE)
      rows << row
      chebi_ids << row["chebi_id"] if row["chebi_id"]
    end

    metabolite_by_chebi = Metabolite.where(chebi_id: chebi_ids.to_a).pluck(:chebi_id, :id).to_h

    m_objs  = []
    gm_objs = []
    skipped = 0
    seen_pairs          = Set.new
    m_exists_cache      = Set.new
    gm_exists_cache     = Set.new

    rows.each do |row|
      gene_accession = row["gene_accession"]
      organism_id    = row["organism_id"]
      gene_name      = row["gene_name"]
      rhea_id        = row["rhea_id"]
      chebi_id       = row["chebi_id"]

      unless gene_name && rhea_id && chebi_id
        skipped += 1
        next
      end

      genome_id = Genome.where(organism_id: organism_id).pick(:id)
      unless genome_id
        skipped += 1
        next
      end

      gene_id = nil
      if gene_accession
        gene_id = Gene.where(uniprot_accession: gene_accession, genome_id: genome_id).pick(:id)
      end
      gene_id ||= Gene.where(symbol: gene_name, genome_id: genome_id).pick(:id) if gene_name

      metabolite_id = metabolite_by_chebi[chebi_id]

      unless gene_id && metabolite_id
        skipped += 1
        next
      end

      key = [ gene_id, genome_id, metabolite_id, rhea_id ]
      next unless seen_pairs.add?(key)

      m_key  = [ genome_id, metabolite_id ]
      gm_key = [ gene_id, metabolite_id, rhea_id ]

      unless m_exists_cache.include?(m_key) ||
             Metabolome.exists?(genome_id: genome_id, metabolite_id: metabolite_id)
        m_objs << {
          genome_id:     genome_id,
          metabolite_id: metabolite_id,
          created_at:    Time.current,
          updated_at:    Time.current
        }
        m_exists_cache << m_key
      end

      unless gm_exists_cache.include?(gm_key) ||
             GeneMetabolite.exists?(gene_id: gene_id, metabolite_id: metabolite_id, rhea_id: rhea_id)
        gm_objs << {
          gene_id:       gene_id,
          metabolite_id: metabolite_id,
          rhea_id:       rhea_id,
          created_at:    Time.current,
          updated_at:    Time.current
        }
        gm_exists_cache << gm_key
      end
    end

    ActiveRecord::Base.transaction do
      m_objs.each_slice(500)  { |s| Metabolome.insert_all(s, returning: false) }
      gm_objs.each_slice(500) { |s| GeneMetabolite.insert_all(s, returning: false) }
    end

    puts "Import completed | Metabolome: #{m_objs.size}, GeneMetabolite: #{gm_objs.size}, Skipped: #{skipped}"
  end

  desc "List, or with APPLY=1 remove, lipid species a yeast genome's metabolome lists but yeast cannot make " \
       "(ACCESSION=GCF_000146045.2 [APPLY=1] [OUT=file.csv])"
  task prune_unmade_lipids: :environment do
    genome = Genome.find_by!(accession_number: ENV.fetch("ACCESSION") { abort "ACCESSION= is required" })
    abort "#{genome.accession_number} (#{genome.species}) is not a species UnmadeLipids names" unless UnmadeLipids.applies_to?(genome)

    rows = UnmadeLipids.rows(genome)
    out = Pathname(ENV["OUT"].presence || Rails.root.join("tmp", "unmade_lipids_#{genome.accession_number}_#{Time.current.utc.strftime('%Y%m%d%H%M%S')}.csv"))
    abort "#{out} exists, and may be the only record of an earlier prune; give another OUT" if out.exist?
    CSV.open(out, "w") do |csv|
      csv << %w[genome_accession metabolite_id euglid_id hmdb_id name predicted confidence reference]
      rows.each do |row|
        csv << [ genome.accession_number, row.metabolite_id, row.metabolite.euklid_id, row.metabolite.hmdb_id,
                 row.metabolite.name, row.predicted, row.confidence, row.reference ]
      end
    end
    puts "#{rows.size} of #{genome.metabolomes.count} metabolome rows are lipid species with a polyunsaturated chain; listed in #{out}"
    if ENV["APPLY"] == "1"
      Metabolome.transaction { Metabolome.where(id: rows.map(&:id)).delete_all }
      puts "removed #{rows.size}; restore with: rake metabolites:restore_metabolome FILE=#{out}"
    else
      puts "dry run: APPLY=1 removes them"
    end
  end

  desc "Put back metabolome rows a prune removed (FILE=the CSV it wrote)"
  task restore_metabolome: :environment do
    file = ENV.fetch("FILE") { abort "FILE= is required" }
    restored = 0
    CSV.foreach(file, headers: true) do |row|
      genome = Genome.find_by!(accession_number: row["genome_accession"])
      kept = Metabolome.find_or_create_by!(genome: genome, metabolite_id: row["metabolite_id"]) do |metabolome|
        metabolome.assign_attributes(row.to_h.slice("predicted", "confidence", "reference"))
      end
      restored += 1 if kept.previously_new_record?
    end
    puts "restored #{restored} metabolome rows"
  end
end
