# Rails owns queue/confirmation events and annotation export. Computation in
# the bioservice has its own receipt, which embeds this small orchestration file.
class SubmissionRunReceipt
  def self.event(job, name)
    update(job) { |receipt| receipt["events"][name] = Time.current.iso8601(6) }
  end

  def self.measure(job, name)
    started = Process.clock_gettime(Process::CLOCK_MONOTONIC)
    outcome = "completed"
    begin
      yield
    rescue => error
      outcome = "failed"
      raise
    ensure
      update(job) do |receipt|
        receipt["stages"][name] = {
          "wall_seconds" => Process.clock_gettime(Process::CLOCK_MONOTONIC) - started,
          "outcome" => outcome, "measurement" => "measured",
          "peak_rss_bytes" => nil, "cpu_seconds" => nil
        }
      end
    end
  end

  # The receipt records a run; it is never a condition of one. It is written on
  # the paths that confirm a reference and enqueue its comparison, so a write
  # that fails is logged rather than raised, an unreadable receipt is started
  # afresh, and each writer uses its own temporary file.
  def self.update(job)
    directory = JobArtifacts.upload_dir(job)
    return unless directory && Dir.exist?(directory)

    path = File.join(directory, "orchestration.receipt.json")
    receipt = read(path)
    yield receipt
    receipt["waiting"] = {
      "matching_queue_seconds" => elapsed(receipt, "matching_enqueued", "matching_started"),
      "confirmation_seconds" => elapsed(receipt, "awaiting_confirmation", "reference_selected"),
      "comparison_queue_seconds" => elapsed(receipt, "comparison_enqueued", "comparison_started")
    }
    tmp = "#{path}.#{Process.pid}.#{SecureRandom.hex(4)}.tmp"
    File.write(tmp, JSON.generate(receipt))
    File.rename(tmp, path)
  rescue SystemCallError => error
    Rails.logger.warn("Orchestration receipt for #{job.job_id} not written: #{error.class}: #{error.message}")
  ensure
    File.delete(tmp) if tmp && File.exist?(tmp)
  end
  private_class_method :update

  def self.read(path)
    return { "events" => {}, "stages" => {} } unless File.file?(path)

    JSON.parse(File.read(path))
  rescue JSON::ParserError
    { "events" => {}, "stages" => {}, "recovered_from_unreadable_receipt" => true }
  end
  private_class_method :read

  def self.elapsed(receipt, first, last)
    start, stop = receipt["events"].values_at(first, last)
    return { "seconds" => nil, "measurement" => "unavailable" } unless start && stop

    { "seconds" => [ Time.iso8601(stop) - Time.iso8601(start), 0 ].max, "measurement" => "measured" }
  end
  private_class_method :elapsed
end
