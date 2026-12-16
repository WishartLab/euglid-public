class ExampleResultsController < ApplicationController
  def show
    kind = params[:kind].to_s
    job = ExampleResult.fetch!(kind)

    destination = kind == "fasta" ? results_path(job.job_id) : variant_path(job.job_id)
    redirect_to destination
  rescue ExampleResult::Unavailable => e
    Rails.logger.warn("Example result unavailable: #{e.message}")
    fallback = case params[:kind].to_s
               when "vcf", "eukaryote_vcf" then variants_home_path(tab: params[:kind].to_s)
               else annotate_path
               end
    redirect_to fallback, alert: "That processed example is temporarily unavailable."
  end
end
