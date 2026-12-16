module TutorialHelper
  # The tutorial pages, in the order their tabs appear.
  TUTORIALS = [
    { path: "/tutorial", label: "Walkthrough" },
    { path: "/tutorial/genomes", label: "Genomes and FASTA in depth" },
    { path: "/tutorial/variants", label: "Variants in depth" }
  ].freeze

  # A screenshot from public/tutorial with its caption. Width and height are the
  # image's own, so the page does not shift as screenshots load.
  def tutorial_figure(src, alt:, width:, height:, caption:)
    tag.figure(class: "tutorial-figure") do
      safe_join([
        image_tag("/tutorial/#{src}", alt: alt, width: width, height: height, loading: "lazy", decoding: "async"),
        tag.figcaption(caption)
      ])
    end
  end
end
