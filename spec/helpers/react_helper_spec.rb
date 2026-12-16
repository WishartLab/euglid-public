require "rails_helper"

RSpec.describe ReactHelper, type: :helper do
  describe "#react_component" do
    subject(:mount_point) do
      Capybara.string(
        helper.react_component(
          "GenomeViewer",
          identifier: "GCF_000001",
          title: "A genome's title"
        )
      ).find("div")
    end

    it "renders a Stimulus-managed React mount point" do
      expect(mount_point["data-controller"]).to eq("react")
      expect(mount_point["data-react-component-value"]).to eq("GenomeViewer")
    end

    it "serializes props as JSON without losing escaped characters" do
      expect(JSON.parse(mount_point["data-react-props-value"])).to eq(
        "identifier" => "GCF_000001",
        "title" => "A genome's title"
      )
    end

    it "uses an empty props object by default" do
      element = Capybara.string(helper.react_component("Header")).find("div")

      expect(JSON.parse(element["data-react-props-value"])).to eq({})
    end
  end
end
