# The gene panels built on this server, for the candidate list's panel control.
#
# Public for the same reason the HPO term search and the filter-template list are:
# it describes what this deployment can prioritize by, not anybody's data. A panel
# is a set of gene symbols with a recipe attached; nothing about a submission is
# reachable from it.
#
# `built_at` and `gene_count` ride along because a panel is versioned by rebuild
# rather than by a version column. A reader choosing between two panels needs to
# know when each was resolved — an HPO-derived panel means something different six
# months later as the ontology moves, which is why membership is stored rather
# than re-queried.
class Api::GenePanelsController < Api::BaseController
  # GET /api/gene_panels
  def index
    panels = GenePanel.order(:name).map do |panel|
      {
        slug: panel.slug,
        name: panel.name,
        description: panel.description,
        source: panel.source,
        gene_count: panel.gene_count,
        built_at: panel.built_at&.iso8601
      }
    end

    # An empty list is an answer, not an error: a host that has run no
    # `rake gene_panels:build_*` has no panels, and the control says so rather than
    # offering a filter that could only ever return nothing.
    render json: { panels: panels }
  end
end
