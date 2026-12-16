namespace :genomes do
  desc "Collect named UCSC cytobands for complete references [ACCESSION=...] [UCSC_DB=...] [FORCE=1] [DRY_RUN=1] [LIMIT=n]"
  task karyotypes: :environment do
    accession = ENV["ACCESSION"].presence
    override = ENV["UCSC_DB"].presence
    abort "UCSC_DB requires ACCESSION" if override && !accession
    scope = Genome.where(status: "complete").select(:id, :accession_number, :paired_accession, :assembly_info, :species)
    scope = scope.where(accession_number: accession) if accession
    abort "No complete reference for #{accession}" if accession && !scope.exists?
    scope = scope.limit(Integer(ENV["LIMIT"])) if ENV["LIMIT"].present?

    collector = ReferenceKaryotype.new
    failures = 0
    scope.find_each do |genome|
      id = genome.accession_number
      file = ReferenceKaryotype.path(id)
      next unless file
      if file.file? && ENV["FORCE"] != "1"
        puts "#{id}: already collected"
        next
      end
      begin
        db = collector.database(genome, override: override)
        if ENV["DRY_RUN"] == "1"
          puts "#{id}: candidate UCSC #{db} (band availability and sequences checked during collection)"
          next
        end
        data = collector.collect(genome, db)
        collector.write(data)
        count = data[:chromosomes].values.sum { |row| row[:bands].size }
        puts "#{id}: collected #{count} bands from UCSC #{db} into #{file}"
      rescue ReferenceKaryotype::Unavailable => e
        puts "#{id}: skipped (#{e.message})"
      rescue StandardError => e
        warn "#{id}: failed (#{e.message})"
        failures += 1
      end
    end
    abort "#{failures} karyotype collection(s) failed" if failures.positive?
  end
end
