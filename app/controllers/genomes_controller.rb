class GenomesController < ApplicationController
  def show
    @accession = params[:accession]
    @genome = Genome.find_by(accession_number: @accession)
    redirect_to root_path, alert: "Genome not found" unless @genome
  end

  # The metabolome is now a section of the genome page; old links land on it.
  def metabolites
    redirect_to "#{genome_path(params[:accession])}#metabolites", status: :moved_permanently
  end
end
