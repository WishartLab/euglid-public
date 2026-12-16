# GET /api/genes/:id/protein_structure: a reference gene's protein structures
# for the genome viewer's gene card (GeneProteinStructure). The card asks only
# when a reader opens the 3D view, so a gene click alone fetches nothing.
#
# Public, like the reference genes, and throttled per client (Rack::Attack
# "gene_protein_structures/client"), since a first look at a protein makes the
# bioservice fetch its files from PDBe and AlphaFold DB.
class Api::GeneProteinStructuresController < Api::BaseController
  def show
    gene = Gene.find_by(id: params[:id])
    return render_not_found("Gene") unless gene

    render json: GeneProteinStructure.for(gene)
  rescue BioServiceClient::Error => error
    # An empty card would read as "no structure exists".
    Rails.logger.warn("Structure lookup failed for gene #{params[:id]}: #{error.message}")
    render json: { error: "Protein structures cannot be fetched right now. Please retry in a minute." },
           status: :service_unavailable
  end
end
