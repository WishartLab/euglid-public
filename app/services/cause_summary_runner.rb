require "open3"

# Runs the evidence panel's "Is this the cause?" code (causeSummary.js) for a
# case report's findings, through Node (lib/case_reports/cause_summary.mjs), so
# the five points in a report are the ones the reviewer saw rather than a second
# implementation that could drift from them.
#
# Returns [{allele_id => points}, nil], or [{}, reason] when Node cannot run it;
# the report then says the points were not computed rather than failing.
module CauseSummaryRunner
  SCRIPT = Rails.root.join("lib/case_reports/cause_summary.mjs").to_s.freeze
  TIMEOUT = 60

  module_function

  def call(rows:, run:, leading:)
    return [ {}, nil ] if rows.empty?

    input = { rows: rows, run: run, leading: leading }.to_json
    out, err, status = Open3.capture3("timeout", TIMEOUT.to_s, node, SCRIPT, stdin_data: input)
    return [ {}, "Node could not compute them (#{err.to_s.strip.lines.last&.strip || "exit #{status.exitstatus}"})" ] unless status.success?

    [ JSON.parse(out).transform_keys(&:to_i), nil ]
  rescue Errno::ENOENT, JSON::ParserError => e
    [ {}, "Node could not compute them (#{e.message})" ]
  end

  def node = ENV.fetch("NODE_BIN", "node")
end
