require "rails_helper"
require "rake"
require "socket"
require "tmpdir"

# The helper module is defined by the rake file, which must load before the describe below names it.
Rails.application.load_tasks unless Rake::Task.task_defined?("regulatory:ingest_sources")

# The download helper behind regulatory:ingest_sources. On 2026-12-01 two
# sources redirected and the helper took the redirect as a failure: the GO
# ontology (purl.obolibrary.org -> geneontology.org) and GTRD (https -> http on
# port 8888, with raw brackets in the path), so Arabidopsis got no links and
# regulatory:go_terms found no ontology.
RSpec.describe RegulatoryRakeHelpers do
  # A one-thread HTTP server: path => [status, headers, body]. Any other path is a 404.
  def serve(routes)
    server = TCPServer.new("127.0.0.1", 0)
    seen = []
    thread = Thread.new do
      loop do
        client = server.accept
        path = client.gets.to_s.split(" ")[1]
        seen << path
        while (line = client.gets) && line != "\r\n"; end
        status, headers, body = routes.fetch(path, [ "404 Not Found", {}, "missing" ])
        head = headers.merge("Content-Length" => body.bytesize, "Connection" => "close").map { |k, v| "#{k}: #{v}\r\n" }.join
        client.write("HTTP/1.1 #{status}\r\n#{head}\r\n#{body}")
        client.close
      end
    rescue IOError
      nil
    end
    yield "http://127.0.0.1:#{server.addr[1]}", seen
  ensure
    server&.close
    thread&.kill
  end

  around do |example|
    Dir.mktmpdir { |dir| @dir = Pathname(dir); example.run }
  end

  it "follows a redirect whose target has raw brackets, and saves the file" do
    routes = {
      "/start" => [ "301 Moved Permanently", { "Location" => "/promoter[-1000,+100]/AT1.txt" }, "" ],
      "/promoter%5B-1000,+100%5D/AT1.txt" => [ "200 OK", {}, "ID\tGene symbol\n" ]
    }
    serve(routes) do |base, seen|
      dest = @dir.join("AT1.txt")
      expect { described_class.download_if_missing("#{base}/start", dest, force: false, label: "t", quiet: true) }
        .not_to output.to_stderr
      expect(dest.read).to eq("ID\tGene symbol\n")
      expect(seen).to eq([ "/start", "/promoter%5B-1000,+100%5D/AT1.txt" ])
    end
  end

  it "leaves neither the file nor a partial one when the source fails, so a rerun fetches again" do
    serve({}) do |base, _seen|
      dest = @dir.join("go-basic.obo")
      expect { described_class.download_if_missing("#{base}/go-basic.obo", dest, force: false, label: "GO", quiet: true) }
        .to output(/GO: FAILED .*HTTP 404/).to_stderr
      expect(@dir.children).to be_empty
    end
  end

  it "gives up on a redirect loop" do
    serve("/a" => [ "302 Found", { "Location" => "/a" }, "" ]) do |base, seen|
      expect { described_class.http_get("#{base}/a", &:read_body) }.to raise_error(/more than 5 redirects/)
      expect(seen.size).to eq(6)
    end
  end

  it "returns what the block makes of the final response" do
    serve("/list/" => [ "200 OK", {}, '<a href="P12345.txt">' ]) do |base, _seen|
      expect(described_class.http_get("#{base}/list/", &:read_body)).to include("P12345.txt")
    end
  end
end
