module Api
  # The cascades a submission may choose between (F4).
  #
  # The API has accepted `filter_template` since the templates landed and the
  # upload form never sent it, so every web submission ran the default and the
  # published cascades — the ones F5, F5b and F8 exist to reproduce — were
  # reachable only from the command line.
  #
  # Served rather than hardcoded in the form: `FilterTemplates` already holds the
  # names, which are CNV and which are not, and what each one is for. A second
  # copy in JavaScript is a second thing to forget when a cascade is added.
  class FilterTemplatesController < BaseController
    def index
      render json: { templates: FilterTemplates.catalog }
    end
  end
end
