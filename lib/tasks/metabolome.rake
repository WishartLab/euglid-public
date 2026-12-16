namespace :metabolome do

    desc "Connect genes to metabolites via Rhea and ChEBI: TSV=/path"
    task import_rhea: :environment do
        CSV.foreach("data/genes_rhea_chebi_flat.tsv", col_sep: "\t", headers: true) do |row|
            metabolite = Metabolite.find_by(chebi_id: row["chebi_id"])
            genome = Genome.find_by(organism_id: row["organism_id"])
            if genome.nil?
                text = row["organism"]

                species = text.sub(/\s*\(.*\)/, "").strip
                paren_matches = text.scan(/\((.*?)\)/).flatten

                genome = Genome.find_by(species: species)

                unless genome
                    paren_matches.each do |name|
                        genome = Genome.find_by(common_name: name)
                        break if genome.present?
                    end
                end
            end
            if genome.present? && metabolite.present?
                protein_name = row["protein_name"].sub(/\s*\(.*\)/, "").strip
                protein_parens = row["protein_name"].scan(/\((.*?)\)/).flatten
                gene = Gene.find_by(uniprot_accession: row["gene_accession"], genome_id: genome.id) || Gene.find_by(symbol: row["gene_name"], genome_id: genome.id) || Gene.find_by(name: protein_name, genome_id: genome.id)
                if gene.nil?
                    protein_parens.each do |name|
                        gene = Gene.find_by(name: name, genome_id: genome.id)
                        break if gene.present?
                    end
                end
                if gene.present?
                    gene_metabolite = GeneMetabolite.find_or_create_by(gene_id: gene.id, metabolite_id: metabolite.id, rhea_id: row["rhea_id"])
                    puts "Connected #{gene.symbol} (#{gene.name}) to #{metabolite.name} (#{metabolite.chebi_id}) via Rhea #{row["rhea_id"]}"
                else
                    puts "Gene not found for #{row["protein_name"]} in #{genome.species}"
                end
                metabolome = Metabolome.find_or_create_by(metabolite_id: metabolite.id, genome_id: genome.id)
                puts "Connected #{metabolite.name} to #{genome.species} in the metabolome"
            elsif metabolite.nil? && genome.present?
                puts "Metabolite not found for #{row["chebi_id"]}"
            elsif genome.nil? && metabolite.present?
                puts "Genome not found for #{row["organism"]}"
            else
                puts "Metabolite & genome not found for #{row["chebi_id"]} or #{row["protein_name"]}"
            end
        end
    end

    desc "Connect genes to metabolites via PathBank"
    task import_pathbank: :environment do
        CSV.foreach("data/genes_pathbank_chebi_flat.tsv", col_sep: "\t", headers: true) do |row|
            metabolite = Metabolite.find_by(chebi_id: row["chebi_id"])
            genome = Genome.find_by(organism_id: row["organism_id"]) || Genome.find_by(species: row["organism"])
            if genome.present? && metabolite.present?
                gene = Gene.find_by(symbol: row["gene_name"], genome_id: genome.id) || Gene.find_by(name: row["protein_name"], genome_id: genome.id)
                if gene.present?
                    gene_metabolite = GeneMetabolite.find_or_create_by(gene_id: gene.id, metabolite_id: metabolite.id, pathbank_id: row["pathbank_id"])
                    puts "Connected #{gene.symbol} (#{gene.name}) to #{metabolite.name} (#{metabolite.chebi_id}) via PathBank #{row["pathbank_id"]}"
                else
                    puts "Gene not found for #{row["gene_name"]} in #{genome.organism_name}"
                end
                metabolite = Metabolome.find_or_create_by(metabolite_id: metabolite.id, genome_id: genome.id)
                puts "Connected #{metabolite.name} to #{genome.organism_name} in the metabolome"
            else
                puts "Metabolite or genome not found for #{row["chebi_id"]} or #{row["protein_name"]}"
            end
        end
    end
end