namespace :mysql do
  desc "[DEPRECATED — superseded by pgloader] Migrate data from the old Django MySQL database to Rails PostgreSQL"
  # NOTE: This task assigns SecureRandom.uuid to id columns. After the
  # bigint-PK conversion (migration 20260520120000_convert_uuid_pks_to_bigint),
  # inserts will fail. Use pgloader for fresh imports — see tools/migrate.load.
  task migrate: :environment do
    require "mysql2"
    require "json"
    require "securerandom"

    config = {
      host:     ENV.fetch("MYSQL_HOST", "localhost"),
      port:     ENV.fetch("MYSQL_PORT", "3306").to_i,
      username: ENV.fetch("MYSQL_USER", "euklid"),
      password: ENV.fetch("MYSQL_PASSWORD", ""),
      database: ENV.fetch("MYSQL_DATABASE", "euklid_development"),
      encoding: "utf8mb4"
    }

    socket = ENV["MYSQL_SOCKET"]
    config[:socket] = socket if socket.present?

    puts "Connecting to MySQL: #{config[:host]}:#{config[:port]}/#{config[:database]} as #{config[:username]}"
    mysql = Mysql2::Client.new(config)

    # ID mapping hashes: old MySQL integer ID → new PostgreSQL UUID
    genome_ids    = {}
    chromosome_ids = {}
    gene_ids      = {}
    metabolite_ids = {}

    now = Time.current

    # --- Helper to parse MySQL JSON columns ---
    parse_json = lambda do |val|
      return nil if val.nil?
      val.is_a?(String) ? JSON.parse(val) : val
    rescue JSON::ParserError
      nil
    end

    # Coerce a parsed JSON value into a flat Ruby array of strings for text[] columns
    to_pg_array = lambda do |val|
      parsed = parse_json.call(val)
      return [] if parsed.nil?
      Array(parsed).map(&:to_s)
    end

    ActiveRecord::Base.transaction do
      # ============================
      # 1. GENOMES (no FKs)
      # ============================
      puts "\n=== Migrating genomes ==="
      rows = mysql.query("SELECT * FROM genomes", as: :hash)
      rows.each do |r|
        new_id = SecureRandom.uuid
        genome_ids[r["id"]] = new_id

        Genome.create!(
          id:                     new_id,
          accession_number:       r["accession_number"],
          paired_accession:       r["paired_accession"],
          status:                 r["status"],
          message:                r["message"],
          error_msg:              r["error_msg"],
          cgview_json:            parse_json.call(r["cgview_json"]),
          cgview_json_path:       r["cgview_json_path"],
          similarity_tsv_path:    r["similarity_tsv_path"],
          sourmash_signature_path: r["sourmash_signature_path"],
          organism_id:            r["organism_id"],
          genome_name:            r["genome_name"],
          common_name:            r["common_name"],
          sequence_length:        r["sequence_length"],
          adenine_count:          r["adenine_count"],
          cytosine_count:         r["cytosine_count"],
          thymine_count:          r["thymine_count"],
          guanine_count:          r["guanine_count"],
          nucleotide_count:       r["nucleotide_count"],
          genes:                  r["genes"],
          chromosome_count:       r["chromosome_count"],
          protein_count:          r["protein_count"],
          protein_coding:         r["protein_coding"],
          non_coding:             r["non_coding"],
          pseudogene:             r["pseudogene"],
          other_genes:            r["other_genes"],
          busco_score:            r["busco_score"],
          kingdom:                r["kingdom"],
          phylum:                 r["phylum"],
          class_name:             r["class_name"],
          order_name:             r["order_name"],
          family:                 r["family"],
          genus:                  r["genus"],
          species:                r["species"],
          proteome_id:            r["proteome_id"],
          taxon_mnemonic:         r["taxon_mnemonic"],
          taxonomic_lineage:      r["taxonomic_lineage"],
          created_at:             r["created_at"] || now,
          updated_at:             r["updated_at"] || now
        )
      end
      puts "  Migrated #{genome_ids.size} genomes"

      # ============================
      # 2. METABOLITES (no FKs)
      # ============================
      puts "\n=== Migrating metabolites ==="
      rows = mysql.query("SELECT * FROM metabolites", as: :hash)
      rows.each do |r|
        new_id = SecureRandom.uuid
        metabolite_ids[r["id"]] = new_id

        Metabolite.create!(
          id:                   new_id,
          euklid_id:            r["euklid_id"],
          chebi_id:             r["chebi_id"],
          hmdb_id:              r["hmdb_id"],
          name:                 r["name"],
          export:               r["export"] == 1 || r["export"] == true,
          description:          r["description"],
          cas:                  r["cas"],
          state:                r["state"],
          smiles:               r["smiles"],
          formula:              r["formula"],
          inchi:                r["inchi"],
          inchikey:             r["inchikey"],
          iupac:                r["iupac"],
          logp:                 r["logp"],
          pka:                  r["pka"],
          average_mass:         r["average_mass"],
          mono_mass:            r["mono_mass"],
          alogps_solubility:    r["alogps_solubility"],
          alogps_logp:          r["alogps_logp"],
          acceptor_count:       r["acceptor_count"],
          donor_count:          r["donor_count"],
          rotatable_bond_count: r["rotatable_bond_count"],
          polar_surface_area:   r["polar_surface_area"],
          refractivity:         r["refractivity"],
          polarizability:       r["polarizability"],
          traditional_iupac:    r["traditional_iupac"],
          formal_charge:        r["formal_charge"],
          physiological_charge: r["physiological_charge"],
          pka_strongest_acidic: r["pka_strongest_acidic"],
          pka_strongest_basic:  r["pka_strongest_basic"],
          created_at:           r["created_at"] || now,
          updated_at:           r["updated_at"] || now
        )
      end
      puts "  Migrated #{metabolite_ids.size} metabolites"

      # ============================
      # 3. CHROMOSOMES (FK → genomes)
      # ============================
      puts "\n=== Migrating chromosomes ==="
      rows = mysql.query("SELECT * FROM chromosomes", as: :hash)
      rows.each do |r|
        new_id = SecureRandom.uuid
        chromosome_ids[r["id"]] = new_id

        Chromosome.create!(
          id:                new_id,
          genome_id:         genome_ids[r["genome_id"]],
          chr_accession:     r["chr_accession"],
          genome_accession:  r["genome_accession"],
          sequence:          r["sequence"],
          sequence_length:   r["sequence_length"],
          adenine_count:     r["adenine_count"],
          cytosine_count:    r["cytosine_count"],
          thymine_count:     r["thymine_count"],
          guanine_count:     r["guanine_count"],
          created_at:        now,
          updated_at:        now
        )
      end
      puts "  Migrated #{chromosome_ids.size} chromosomes"

      # ============================
      # 4. GENES (FK → genomes, chromosomes)
      # ============================
      puts "\n=== Migrating genes ==="
      gene_count = 0
      rows = mysql.query("SELECT * FROM genes", as: :hash)
      rows.each do |r|
        new_id = SecureRandom.uuid
        gene_ids[r["id"]] = new_id

        Gene.create!(
          id:                      new_id,
          genome_id:               genome_ids[r["genome_id"]],
          chromosome_id:           chromosome_ids[r["chromosome_id"]],
          name:                    r["name"],
          gene_function:           r["gene_function"],
          transcript_accession:    r["transcript_accession"],
          protein_accession:       r["protein_accession"],
          chromosome_accession:    r["chromosome_accession"],
          genome_accession:        r["genome_accession"],
          gene_id:                 r["gene_id"],
          symbol:                  r["symbol"],
          gene_type:               r["gene_type"],
          locus_tag:               r["locus_tag"],
          start:                   r["start"],
          stop:                    r["stop"],
          orientation:             r["orientation"],
          nucleotide_sequence:     r["nucleotide_sequence"],
          protein_sequence:        r["protein_sequence"],
          molecular_weight:        r["molecular_weight"],
          gc_content:              r["gc_content"],
          gc_skew:                 r["gc_skew"],
          theoretical_pi:          r["theoretical_pi"],
          uv_absorbance:           r["uv_absorbance"],
          cysteine_content:        r["cysteine_content"],
          methionine_content:      r["methionine_content"],
          cys_met_ratio:           r["cys_met_ratio"],
          tryptophan_content:      r["tryptophan_content"],
          tyrosine_content:        r["tyrosine_content"],
          tryp_tyr_ratio:          r["tryp_tyr_ratio"],
          # jsonb columns (stay as hashes)
          go_biological_processes: parse_json.call(r["go_biological_processes"]) || {},
          go_cellular_components:  parse_json.call(r["go_cellular_components"]) || {},
          go_molecular_functions:  parse_json.call(r["go_molecular_functions"]) || {},
          gene_placed:             r["gene_placed"] == 1 || r["gene_placed"] == true,
          uniprot_accession:       r["uniprot_accession"],
          protein_name_full:       r["protein_name_full"],
          # text[] array columns (MySQL JSON arrays → PG arrays)
          gene_synonyms:           to_pg_array.call(r["gene_synonyms"]),
          keywords:                to_pg_array.call(r["keywords"]),
          pdb_ids:                 to_pg_array.call(r["pdb_ids"]),
          interpro_ids:            to_pg_array.call(r["interpro_ids"]),
          pfam_ids:                to_pg_array.call(r["pfam_ids"]),
          ec_numbers:              to_pg_array.call(r["ec_numbers"]),
          # jsonb columns (stay as hashes)
          pathway:                 parse_json.call(r["pathway"]) || {},
          catalytic_activity:      parse_json.call(r["catalytic_activity"]) || {},
          subunit_structure:       r["subunit_structure"],
          tissue_specificity:      r["tissue_specificity"],
          disease_association:     parse_json.call(r["disease_association"]) || {},
          subcellular_location:    parse_json.call(r["subcellular_location"]) || {},
          protein_families:        parse_json.call(r["protein_families"]) || {},
          domains:                 parse_json.call(r["domains"]) || {},
          active_sites:            parse_json.call(r["active_sites"]) || {},
          binding_sites:           parse_json.call(r["binding_sites"]) || {},
          transmembrane_regions:   parse_json.call(r["transmembrane_regions"]) || {},
          signal_peptide:          parse_json.call(r["signal_peptide"]) || {},
          protein_existence:       r["protein_existence"],
          created_at:              now,
          updated_at:              now
        )
        gene_count += 1
        print "\r  Migrated #{gene_count} genes..." if (gene_count % 500).zero?
      end
      puts "\r  Migrated #{gene_count} genes"

      # ============================
      # 5. METABOLOMES (FK → genomes, metabolites)
      # ============================
      puts "\n=== Migrating metabolomes ==="
      metabolome_count = 0
      rows = mysql.query("SELECT * FROM metabolomes", as: :hash)
      rows.each do |r|
        gid = genome_ids[r["genome_id"]]
        mid = metabolite_ids[r["metabolite_id"]]
        next unless gid && mid

        Metabolome.create!(
          genome_id:     gid,
          metabolite_id: mid,
          created_at:    now,
          updated_at:    now
        )
        metabolome_count += 1
      end
      puts "  Migrated #{metabolome_count} metabolomes"

      # ============================
      # 6. GENE METABOLITES (FK → genes, metabolites)
      # ============================
      puts "\n=== Migrating gene_metabolites ==="
      gm_count = 0
      rows = mysql.query("SELECT * FROM gene_metabolites", as: :hash)
      rows.each do |r|
        gid = gene_ids[r["gene_id"]]
        mid = metabolite_ids[r["metabolite_id"]]
        next unless gid && mid

        GeneMetabolite.create!(
          gene_id:       gid,
          metabolite_id: mid,
          rhea_id:       r["rhea_id"],
          created_at:    now,
          updated_at:    now
        )
        gm_count += 1
      end
      puts "  Migrated #{gm_count} gene_metabolites"

      # ============================
      # 7. JOBS (job_id preserved if present, else new UUID)
      # ============================
      puts "\n=== Migrating jobs ==="
      job_count = 0
      rows = mysql.query("SELECT * FROM jobs", as: :hash)
      rows.each do |r|
        jid = r["job_id"].presence || SecureRandom.uuid

        Job.create!(
          job_id:               jid,
          job_type:             r["job_type"],
          status:               r["status"] || "pending",
          current_step:         r["current_step"],
          progress:             r["progress"] || 0,
          reference_species_id: r["reference_species_id"],
          reference_accession:  r["reference_accession"],
          annotation_mode:      r["annotation_mode"].presence,
          genome_filename:      r["genome_filename"],
          genome_file_path:     r["genome_file_path"],
          rnaseq_filename:      r["rnaseq_filename"],
          rnaseq_file_path:     r["rnaseq_file_path"],
          result_accession:     r["result_accession"],
          error_message:        r["error_message"],
          user_id:              r["user_id"],
          ip_address:           r["ip_address"],
          started_at:           r["started_at"],
          completed_at:         r["completed_at"],
          created_at:           r["created_at"] || now,
          updated_at:           r["updated_at"] || now
        )
        job_count += 1
      end
      puts "  Migrated #{job_count} jobs"

      # ============================
      # 8. CLINVAR VARIANTS
      # ============================
      puts "\n=== Migrating clinvar_variants ==="
      total = mysql.query("SELECT COUNT(*) AS cnt FROM clinvar_variants", as: :hash).first["cnt"]
      puts "  Total rows to migrate: #{total}"

      batch_size = 1000
      offset = 0
      cv_count = 0

      while offset < total
        rows = mysql.query(
          "SELECT * FROM clinvar_variants ORDER BY id LIMIT #{batch_size} OFFSET #{offset}",
          as: :hash
        )
        break if rows.count.zero?

        records = rows.map { |r|
          {
            id:                        SecureRandom.uuid,
            chrom:                     r["chrom"],
            pos:                       r["pos"],
            ref:                       r["ref"],
            alt:                       r["alt"],
            variation_id:              r["variation_id"],
            allele_id:                 r["allele_id"],
            rs_id:                     r["rs_id"] || "",
            clinical_significance:     r["clinical_significance"],
            conflicting_significance:  r["conflicting_significance"] || "",
            review_status:             r["review_status"] || "",
            disease_names:             r["disease_names"] || "",
            disease_db_ids:            r["disease_db_ids"] || "",
            gene_info:                 r["gene_info"] || "",
            molecular_consequence:     r["molecular_consequence"] || "",
            variant_type:              r["variant_type"] || "",
            variant_type_so:           r["variant_type_so"] || "",
            origin:                    r["origin"] || "",
            hgvs:                      r["hgvs"] || "",
            other_identifiers:         r["other_identifiers"] || "",
            af_esp:                    r["af_esp"],
            af_exac:                   r["af_exac"],
            af_tgp:                    r["af_tgp"],
            imported_at:               r["imported_at"] || now,
            created_at:                now,
            updated_at:                now
          }
        }

        ClinvarVariant.insert_all(records)
        cv_count += records.size
        offset += batch_size
        print "\r  Migrated #{cv_count}/#{total} clinvar variants..."
      end
      puts "\r  Migrated #{cv_count} clinvar variants"
    end

    mysql.close

    puts "\n=== Migration complete ==="
    puts "  Genomes:          #{Genome.count}"
    puts "  Metabolites:      #{Metabolite.count}"
    puts "  Chromosomes:      #{Chromosome.count}"
    puts "  Genes:            #{Gene.count}"
    puts "  Metabolomes:      #{Metabolome.count}"
    puts "  GeneMetabolites:  #{GeneMetabolite.count}"
    puts "  Jobs:             #{Job.count}"
    puts "  ClinvarVariants:  #{ClinvarVariant.count}"
  end
end
