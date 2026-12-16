# Writes a saved selection's records as a bgzipped VCF with its CSI index, on the
# pipeline host, for the results page's "Filtered VCF" download. The table and map
# never wait for this: they query the result's tables directly.
class EukaryoteVariantExportJob
  include Sidekiq::Job
  sidekiq_options queue: :vcf_processing, retry: 1

  def perform(selection_id)
    selection = EukaryoteVariantSelection.find(selection_id)
    return if selection.export_ready?

    selection.update!(export_status: "running", export_error: nil)
    result = BioServiceClient.export_eukaryote_selection(selection)
    raise BioServiceClient::Error, result["error"] unless result["success"]

    selection.assign_attributes(export_status: "completed", export_path: result.fetch("path"))
    # The checks a download makes: the file and its index, inside this job's result directory.
    EukaryoteVariantArtifacts.new(selection.job, selection: selection).export("index")
    selection.save!
  rescue => e
    selection&.reload&.update!(export_status: "failed", export_error: e.message.truncate(1000))
    raise
  end
end
