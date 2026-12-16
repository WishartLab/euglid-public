# Rack::Attack — early abuse protection for public job submissions.
#
# This is the front line: it runs as middleware (before controllers parse the
# request body, so upload floods are rejected before anything is buffered to
# disk). The DB-backed guards in
# Api::JobsController (active-job cap + short rate window) remain as a second
# layer that still works if Redis is unavailable. See docs/SECURITY.md.
#
# All limits are ENV-tunable so they can be adjusted in production without a
# code deploy.

class Rack::Attack
  # Use Rails' de-proxied client IP (set by ActionDispatch::RemoteIp, which
  # honors trusted proxies) rather than Rack's raw ip, so throttling keys on the
  # client resolved from the production proxy chain.
  class Request < ::Rack::Request
    def remote_ip
      @remote_ip ||= (env["action_dispatch.remote_ip"] || ip).to_s
    end
  end
end

# --- Store: Redis, fail-open -------------------------------------------------
# Dedicated cache pointed at the existing Redis. Short timeouts + an error
# handler mean a Redis blip degrades to "allow" (logged) instead of hanging
# requests or locking users out.
Rack::Attack.cache.store = ActiveSupport::Cache::RedisCacheStore.new(
  url: ENV.fetch("REDIS_URL", "redis://localhost:6379/0"),
  namespace: "rack_attack",
  connect_timeout: 1,
  read_timeout: 0.5,
  write_timeout: 0.5,
  reconnect_attempts: 1,
  error_handler: lambda do |method:, returning:, exception:|
    Rails.logger.warn("[rack-attack] Redis #{method} failed (failing open): #{exception.class}: #{exception.message}")
  end
)

# Enabled everywhere except tests (which fire many requests in a tight loop).
# Specs that exercise Rack::Attack flip this on explicitly.
Rack::Attack.enabled = ENV.fetch("RACK_ATTACK_ENABLED", (!Rails.env.test?).to_s) == "true"

# Limit the public job-creation endpoints. Ordinary browsing and the
# read-only genome APIs remain unaffected, including users sharing a campus or
# office IP address.
job_creation_paths = %w[/api/jobs/reference /api/jobs/file /api/jobs/eukaryote_vcf].freeze

Rack::Attack.throttle(
  "jobs/client",
  limit:  ENV.fetch("RACK_ATTACK_JOBS_LIMIT", 5).to_i.clamp(1, 1_000),
  period: ENV.fetch("RACK_ATTACK_JOBS_PERIOD", 60).to_i.clamp(1, 86_400).seconds
) do |req|
  JobSubmitterKey.generate(req.remote_ip) if req.post? && job_creation_paths.include?(req.path)
end

# A variant model is a minute or so of CPU on the pipeline host. A repeat click
# for one variant is already free (VariantModel's building marker), so this
# bounds how many different variants one client can set modelling at once.
Rack::Attack.throttle(
  "variant_models/client",
  limit:  ENV.fetch("RACK_ATTACK_VARIANT_MODEL_LIMIT", 10).to_i.clamp(1, 1_000),
  period: ENV.fetch("RACK_ATTACK_VARIANT_MODEL_PERIOD", 600).to_i.clamp(1, 86_400).seconds
) do |req|
  JobSubmitterKey.generate(req.remote_ip) if req.post? && req.path.match?(%r{\A/api/analysis_runs/\d+/variants/\d+/structure/model\z})
end

# A gene card's 3D view: a first look at a protein makes the bioservice fetch
# its PDB entry and AlphaFold DB model from EBI, so a client opening card after
# card is held to a pace a reader keeps (GeneProteinStructure).
Rack::Attack.throttle(
  "gene_protein_structures/client",
  limit:  ENV.fetch("RACK_ATTACK_GENE_STRUCTURE_LIMIT", 60).to_i.clamp(1, 1_000),
  period: ENV.fetch("RACK_ATTACK_GENE_STRUCTURE_PERIOD", 600).to_i.clamp(1, 86_400).seconds
) do |req|
  JobSubmitterKey.generate(req.remote_ip) if req.get? && req.path.match?(%r{\A/api/genes/\d+/protein_structure\z})
end

# The Contact page's form (FeedbackMessagesController): a person sends a few
# messages, a script many.
Rack::Attack.throttle(
  "feedback/client",
  limit:  ENV.fetch("RACK_ATTACK_FEEDBACK_LIMIT", 5).to_i.clamp(1, 1_000),
  period: ENV.fetch("RACK_ATTACK_FEEDBACK_PERIOD", 3_600).to_i.clamp(1, 86_400).seconds
) do |req|
  JobSubmitterKey.generate(req.remote_ip) if req.post? && req.path == "/feedback"
end

# --- Responses ---------------------------------------------------------------
Rack::Attack.throttled_responder = lambda do |req|
  retry_after = (req.env["rack.attack.match_data"] || {})[:period] || 60
  [
    429,
    { "Content-Type" => "application/json", "Retry-After" => retry_after.to_s },
    [ { error: "Rate limit exceeded. Please slow down and try again in a moment." }.to_json ]
  ]
end
