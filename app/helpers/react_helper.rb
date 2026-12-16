module ReactHelper
  # Renders a Stimulus-managed mount point for a registered React component.
  #
  # Usage in ERB:
  #   <%= react_component("GenomeViewer", accession: @accession, api_base: "/api") %>
  #
  # The component must have a loader in app/javascript/react/component_registry.js.
  #
  def react_component(name, props = {})
    content_tag(:div, nil,
      data: {
        controller: "react",
        react_component_value: name,
        react_props_value: props.to_json
      }
    )
  end
end
