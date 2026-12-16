require "digest"
require "fileutils"
require "net/http"
require "tempfile"

module RegulatoryData
  class ElementInstaller
    def run!
      config = Elements.config
      root = Elements.root
      FileUtils.mkdir_p(root)
      File.open(root.join("install.lock"), "w") do |lock|
        raise "An ENCODE installation is already running." unless lock.flock(File::LOCK_EX | File::LOCK_NB)
        chromosomes = nil
        sources = config.fetch("sources").map do |source|
          path = root.join("#{source.fetch('id')}-#{source.fetch('sha256')}.bb")
          install_file(source, path) unless path.file?
          raise "Checksum mismatch for #{source['id']}" unless Digest::SHA256.file(path).hexdigest == source.fetch("sha256")
          info = Elements.run(Elements.tool("bigBedInfo"), "-as", "-chroms", path.to_s)
          count = info[/^itemCount: ([\d,]+)/, 1].to_s.delete(",").to_i
          expected_score = source["id"] == "registry" ? "DNase_maxZ" : "DNase_Z_score"
          unless count == config.fetch("element_count") && info.include?(expected_score) && info.include?("fieldCount: 14")
            raise "Unexpected ENCODE4 schema or record count for #{source['id']}"
          end
          sizes = info.scan(/^\s+(chr\S+) \d+ (\d+)$/).to_h.transform_values(&:to_i)
          raise "ENCODE chromosome sizes disagree." if sizes.empty? || (chromosomes && chromosomes != sizes)
          chromosomes ||= sizes
          puts "Verified #{source['label']}: #{count} elements"
          source.merge("file" => path.basename.to_s)
        end
        manifest = config.merge("sources" => sources, "chromosomes" => chromosomes, "installed_at" => Time.now.utc.iso8601)
        Tempfile.create([ "manifest", ".json" ], root) do |file|
          file.write(JSON.pretty_generate(manifest)); file.flush; file.fsync
          File.rename(file.path, root.join("manifest.json"))
        end
        manifest
      end
    end

    private

    def install_file(source, path)
      # An initial manual download can be adopted only after checksum checking.
      cached = Elements.root.join("#{source.fetch('id')}.bb")
      if cached.file? && Digest::SHA256.file(cached).hexdigest == source.fetch("sha256")
        File.rename(cached, path)
        return
      end
      uri = URI(source.fetch("url"))
      raise "Only official HTTPS UCSC artifacts are supported." unless uri.scheme == "https" && uri.host == "hgdownload.gi.ucsc.edu"
      Tempfile.create([ source.fetch("id"), ".bb" ], Elements.root) do |file|
        file.binmode
        puts "Downloading #{source['label']}"
        Net::HTTP.start(uri.host, uri.port, use_ssl: true, open_timeout: 30, read_timeout: 120) do |http|
          http.request_get(uri.request_uri) do |response|
            raise "ENCODE download returned HTTP #{response.code}" unless response.is_a?(Net::HTTPSuccess)
            response.read_body { |chunk| file.write(chunk) }
          end
        end
        file.flush; file.fsync
        raise "Checksum mismatch for #{source['id']}; source snapshot may have changed." unless Digest::SHA256.file(file.path).hexdigest == source.fetch("sha256")
        File.rename(file.path, path)
      end
    end
  end
end
