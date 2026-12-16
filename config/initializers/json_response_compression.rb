require "rack/deflater"

# Compress the JSON the browser fetches whole: the public map response,
# including the surrounding metadata (its stored cgview.json.gz is only one
# field of that response, not the API body), and a FASTA submission's
# comparison, candidate genes, assembly report, map and Helixer predictions, which reach tens of MB for a
# mammalian upload. Rack negotiates gzip, sets Vary, and leaves identity and
# no-transform responses alone. Artifact downloads are served as stored.
compressed_json = %r{\A/api/(?:genome|uploads/[^/]+/(?:comparison|comparison/metadata|genes|assembly-report|submission-map|helixer|helixer-map))\z}
Rails.application.config.middleware.use Rack::Deflater,
  include: [ "application/json" ], sync: false,
  if: ->(env, status, _headers, _body) {
    status == 200 && %w[GET HEAD].include?(env["REQUEST_METHOD"]) && compressed_json.match?(env["PATH_INFO"])
  }
