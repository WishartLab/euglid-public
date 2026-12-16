class MetaboliteController < ApplicationController
  def index
    @metabolites = Metabolite.all
  end

  def show
    @metabolite = Metabolite.find(params[:id])
  end
end