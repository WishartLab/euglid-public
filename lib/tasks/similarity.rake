namespace :genomes do
  desc "Build indexed protein similarity and overview JSON from existing TSVs [ACCESSION=]"
  task similarity: :environment do
    scope = Genome.where.not(similarity_tsv_path: [ nil, "" ])
    scope = scope.where(accession_number: ENV["ACCESSION"]) if ENV["ACCESSION"].present?
    abort "No genomes with similarity TSVs found" unless scope.exists?
    failures = []
    scope.find_each do |genome|
      begin
        result = SimilarityCatalog.build!(genome)
        puts "#{genome.accession_number}: #{result.fetch('counts').inspect}"
      rescue => error
        failures << genome.accession_number
        warn "#{genome.accession_number}: #{error.message}"
      end
    end
    abort "Similarity failed for: #{failures.join(', ')}" if failures.any?
  end
end
