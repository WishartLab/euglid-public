require "ipaddr"
require "openssl"

# Produces a stable, non-reversible key for grouping anonymous submissions from
# the same network address. The raw address is used only for the current request
# and is never persisted with the job.
class JobSubmitterKey
  KEY_CONTEXT = "euglid/job-submitter-key/v1"

  class << self
    def generate(remote_ip)
      OpenSSL::HMAC.hexdigest("SHA256", hmac_key, normalize(remote_ip))
    end

    private

    def hmac_key
      @hmac_key ||= Rails.application.key_generator.generate_key(KEY_CONTEXT, 32)
    end

    def normalize(remote_ip)
      IPAddr.new(remote_ip.to_s).to_s
    rescue IPAddr::InvalidAddressError
      remote_ip.to_s.strip
    end
  end
end
