# Absolute paths to the htslib binaries, and bedtools beside them, resolved once.
#
# Why this exists rather than just calling "bcftools": these binaries usually live
# in a conda environment, not in /usr/bin. An interactive shell has that env on its
# PATH, so everything works when a human runs rake — but a systemd unit does not,
# and Sidekiq inherits systemd's minimal PATH. The failure is
# `Errno::ENOENT - bcftools` from inside a background job, which reads as "bcftools
# is not installed" when in fact it is installed and merely invisible to that process.
#
# Resolution order, first hit wins:
#   1. An explicit override — BCFTOOLS_PATH, TABIX_PATH, BGZIP_PATH, BEDTOOLS_PATH
#   2. HTSLIB_BIN_DIR, for the common case of all three in one conda env
#   3. PATH, via `which`
#   4. Known conda locations on the EUGLID hosts
#
# Callers get an absolute path or a clear error naming what to set. Relying on the
# ambient PATH is what made this environment-dependent in the first place.
module HtslibTools
  class MissingTool < StandardError; end

  TOOLS = %w[bcftools tabix bgzip bedtools].freeze

  # Checked in order. Ordinary conda layouts plus the two EUGLID hosts.
  FALLBACK_DIRS = [
    "/home/ubuntu/miniconda3/envs/euglid-dev/bin",
    "/home/ubuntu/miniconda3/envs/euglid/bin",
    "/apps/euglid/miniconda3/envs/euglid/bin",
    "/opt/conda/envs/euglid/bin",
    "/usr/local/bin",
    "/usr/bin"
  ].freeze

  class << self
    def bcftools = path_for("bcftools")
    def tabix    = path_for("tabix")
    def bgzip    = path_for("bgzip")
    def bedtools = path_for("bedtools")

    def path_for(tool)
      raise ArgumentError, "unknown tool #{tool}" unless TOOLS.include?(tool)
      @resolved ||= {}
      @resolved[tool] ||= resolve(tool) or raise MissingTool, missing_message(tool)
    end

    # nil rather than raising, for preflight checks that want to report rather than fail.
    def available?(tool) = !resolve(tool).nil?

    # {tool => path or nil}, for diagnostics.
    def report = TOOLS.index_with { |t| resolve(t) }

    def reset!
      @resolved = nil
    end

    private

    def resolve(tool)
      explicit = ENV["#{tool.upcase}_PATH"].presence
      return explicit if explicit && File.executable?(explicit)

      if (dir = ENV["HTSLIB_BIN_DIR"].presence)
        candidate = File.join(dir, tool)
        return candidate if File.executable?(candidate)
      end

      # `which` respects whatever PATH this process actually has, which is the
      # right answer when there is one and simply absent under systemd.
      from_path = `which #{tool} 2>/dev/null`.strip
      return from_path if from_path.present? && File.executable?(from_path)

      FALLBACK_DIRS.each do |dir|
        candidate = File.join(dir, tool)
        return candidate if File.executable?(candidate)
      end
      nil
    end

    def missing_message(tool)
      "#{tool} not found. It is usually in a conda environment that systemd-managed " \
      "processes do not have on PATH. Set #{tool.upcase}_PATH to its absolute path, or " \
      "HTSLIB_BIN_DIR to the directory holding bcftools/tabix/bgzip. Looked in: " \
      "$#{tool.upcase}_PATH, $HTSLIB_BIN_DIR, PATH, #{FALLBACK_DIRS.join(', ')}"
    end
  end
end
