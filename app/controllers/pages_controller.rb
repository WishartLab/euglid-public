class PagesController < ApplicationController
  def home
  end

  # The variant tabs moved to EUGLID Variants; old links and bookmarks still land
  # on the form they meant.
  VARIANT_TABS = %w[vcf eukaryote_vcf].freeze

  def annotate
    redirect_to variants_home_path(tab: params[:tab]), status: :moved_permanently if VARIANT_TABS.include?(params[:tab])
  end

  def variants
  end

  def tutorial
  end

  def genome_tutorial
  end

  def variant_tutorial
  end

  def contact
  end

  def citations
    @source_groups = YAML.safe_load_file(Rails.root.join("config/data_sources.yml")).fetch("groups")
  end

  def validation
    @report = ValidationReport.load
    @report_version = Digest::SHA256.hexdigest(JSON.generate(@report)) if @report
    @ladder_report = ValidationReport.load_ladders
    @ladder_version = Digest::SHA256.hexdigest(JSON.generate(@ladder_report)) if @ladder_report
    @variant_report = VariantValidationReport.load
  end

  # The list itself is fetched client-side from /api/jobs/mine, which does the
  # scoping. The shell still represents private account/browser state, so it is
  # neither cacheable nor search-indexable.
  def submissions
    protect_job_response!
  end

  def privacy
  end

  # Free access, the software licence and the data sources' own terms, in one
  # place: the footer of every page and the home page link here.
  def license
  end
end
