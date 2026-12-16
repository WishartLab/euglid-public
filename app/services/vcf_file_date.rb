# `##fileDate=` from a VCF's header, as YYYY-MM-DD.
#
# ClinVar's weekly GRCh38 VCF dates itself this way and nowhere else: the file
# name is the same every week. Read through gunzip for the reason `clinvar:import`
# does, since ClinVar ships BGZF and Zlib stops after its first block, and only
# as far as the header goes.
module VcfFileDate
  DATE = /\A##fileDate=(\d{4})-?(\d{2})-?(\d{2})/

  def self.read(path)
    io = if path.to_s.end_with?(".gz", ".bgz")
      IO.popen([ "gunzip", "-c", "--", path.to_s ], "rb")
    else
      File.open(path, "rb")
    end
    io.each_line do |line|
      break unless line.start_with?("##")

      match = DATE.match(line)
      return match.captures.join("-") if match
    end
    nil
  ensure
    io&.close
  end
end
