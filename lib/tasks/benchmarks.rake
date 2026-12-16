namespace :benchmarks do
  desc "Publish a measured offline accuracy run: RUN_DIR=/absolute/path/to/run"
  task publish_validation: :environment do
    directory = ENV.fetch("RUN_DIR") { abort "Missing RUN_DIR=" }
    puts "Published validation artifacts to #{ValidationReport.publish!(directory)}"
  end

  # The input of bioservice/benchmarks/identification.py (V1): every complete
  # reference with both matching signatures, and its taxonomy.
  desc "Write the reference-identification benchmark manifest: OUT=/absolute/path/identification.json"
  task identification_manifest: :environment do
    out = ENV.fetch("OUT") { abort "Missing OUT=" }
    ranks = { "species" => :species, "genus" => :genus, "family" => :family, "order" => :order_name,
              "class" => :class_name, "phylum" => :phylum, "kingdom" => :kingdom }
    genomes = Genome.where(status: "complete").where.not(sourmash_signature_path: [ nil, "" ])
                    .where.not(proteome_signature_path: [ nil, "" ]).order(:accession_number)
    references = genomes.map do |genome|
      { accession: genome.accession_number,
        lineage: ranks.transform_values { |column| genome[column].presence },
        genome_signature: BioServiceClient.portable_path(genome.sourmash_signature_path),
        proteome_signature: BioServiceClient.portable_path(genome.proteome_signature_path) }
    end
    missing = Genome.where(status: "complete").count - references.size
    File.write(out, JSON.pretty_generate(
      schema_version: 1, kind: "identification", created_at: Time.current.iso8601, references: references,
      limitations: missing.positive? ? [ "#{missing} complete references without both signatures are left out." ] : []
    ))
    puts "Wrote #{references.size} references to #{out}#{missing.positive? ? " (#{missing} without both signatures left out)" : ''}"
  end
end
