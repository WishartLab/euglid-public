require "rails_helper"
require "tmpdir"

# The public structure files the bioservice cached, served from this origin so a
# browser never contacts PDBe or EBI (docs/SECURITY.md), and nothing else.
RSpec.describe "Structure files", type: :request do
  describe "GET /api/structures/:source/:model/:file" do
    around do |example|
      Dir.mktmpdir do |dir|
        @cache = dir
        previous = ENV["STRUCTURE_CACHE_DIR"]
        ENV["STRUCTURE_CACHE_DIR"] = dir
        example.run
      ensure
        ENV["STRUCTURE_CACHE_DIR"] = previous
      end
    end

    def cache_file(relative, body)
      path = File.join(@cache, relative)
      FileUtils.mkdir_p(File.dirname(path))
      File.write(path, body)
    end

    it "serves a cached file to anyone, without a job" do
      cache_file("afdb/AF-Q96J02-2-F1-v6/model.cif", "data_AF\n")

      get "/api/structures/afdb/AF-Q96J02-2-F1-v6/model.cif"

      expect(response).to have_http_status(:ok)
      expect(response.body).to eq("data_AF\n")
      expect(response.media_type).to eq("chemical/x-mmcif")
      expect(response.headers["Cache-Control"]).to include("public")
    end

    it "is a 404 for a file that is not cached" do
      get "/api/structures/pdb/9zzz/entry.cif"
      expect(response).to have_http_status(:not_found)
    end

    it "serves only the cache's own file names" do
      cache_file("pdb/1abc/secrets.txt", "NOT-A-STRUCTURE-FILE")

      get "/api/structures/pdb/1abc/secrets.txt"

      # No route matches, so the file is never read.
      expect(response).to have_http_status(:not_found)
      expect(response.body).not_to include("NOT-A-STRUCTURE-FILE")
    end

    it "does not follow a link out of the cache" do
      outside = Dir.mktmpdir
      File.write(File.join(outside, "entry.cif"), "not ours")
      FileUtils.mkdir_p(File.join(@cache, "pdb"))
      File.symlink(outside, File.join(@cache, "pdb", "escape"))

      get "/api/structures/pdb/escape/entry.cif"

      expect(response).to have_http_status(:not_found)
    ensure
      FileUtils.remove_entry(outside) if outside
    end
  end
end
