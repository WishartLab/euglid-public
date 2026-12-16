require "rails_helper"
require "tmpdir"

# The download is keyed and the files are licensed, so what matters is that a bad
# download never replaces a good one, the key never lands anywhere, and the files
# are readable by the app's account alone. Bodies here are invented, not OMIM's.
RSpec.describe OmimFetcher do
  around do |example|
    Dir.mktmpdir do |dir|
      @root = Pathname.new(dir).join("omim")
      example.run
    end
  end

  let(:key) { "SECRETKEY123" }

  def body(date = "2026-12-14")
    "# Copyright (c) 1966-2026 Johns Hopkins University. Terms apply.\n# Generated: #{date}\n# a header\nrow\n"
  end

  def fetcher(responses = Hash.new { body })
    requested = []
    http = lambda do |url|
      requested << url
      responses[File.basename(url)]
    end
    [ described_class.new(root: @root, key: key, http: http), requested ]
  end

  it "writes all four files to a dated, private folder and points current at it" do
    subject, requested = fetcher

    dated = subject.fetch!

    expect(dated).to eq(@root.join("2026-12-14"))
    expect(dated.children.map { |path| path.basename.to_s })
      .to match_array(%w[genemap2.txt morbidmap.txt mimTitles.txt mim2gene.txt])
    expect(File.readlink(@root.join("current"))).to eq("2026-12-14")
    expect(format("%o", dated.stat.mode & 0o777)).to eq("700")
    expect(format("%o", dated.join("genemap2.txt").stat.mode & 0o777)).to eq("600")
    expect(requested).to include("https://data.omim.org/downloads/#{key}/genemap2.txt",
                                 "https://omim.org/static/omim/data/mim2gene.txt")
    expect(@root.children.map { |path| path.basename.to_s }).to match_array(%w[2026-12-14 current])
  end

  # An expired key can come back as a page that is not OMIM's file at all.
  it "refuses a file without OMIM's copyright line and leaves current alone" do
    subject, = fetcher
    subject.fetch!
    bad, = fetcher(Hash.new { body("2026-12-15") }.merge("genemap2.txt" => "<html>Key expired</html>"))

    expect { bad.fetch! }.to raise_error(described_class::FetchFailed, /genemap2.txt does not look like an OMIM file/)
    expect(File.readlink(@root.join("current"))).to eq("2026-12-14")
    expect(@root.join("2026-12-15")).not_to exist
    expect(@root.children.map { |path| path.basename.to_s }).to match_array(%w[2026-12-14 current])
  end

  it "refuses files from different releases" do
    subject, = fetcher(Hash.new { body }.merge("morbidmap.txt" => body("2026-12-13")))

    expect { subject.fetch! }.to raise_error(described_class::FetchFailed, /disagree on their release date/)
    expect(@root.join("current")).not_to exist
  end

  it "needs a key" do
    expect { described_class.new(root: @root, key: " ").fetch! }
      .to raise_error(described_class::FetchFailed, /OMIM_DOWNLOAD_KEY is not set/)
  end

  # OMIM puts the key in the URL path, so the default client's error message
  # would carry it.
  it "keeps the key out of an HTTP error" do
    subject = described_class.new(root: @root, key: key)
    response = Net::HTTPForbidden.new("1.1", "403", "Forbidden")
    allow(Net::HTTP).to receive(:start).and_return(response)

    expect { subject.send(:get, "https://data.omim.org/downloads/#{key}/genemap2.txt") }
      .to raise_error(described_class::FetchFailed) { |error| expect(error.message).not_to include(key) }
  end
end
