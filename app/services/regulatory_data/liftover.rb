require "open3"

module RegulatoryData
  # Moves a GFF3 to another assembly build with CrossMap (CROSSMAP_PATH
  # overrides the one on PATH) and a UCSC chain file: TFLink's mouse binding
  # sites are on mm10, EUGLID's mouse reference on GRCm39. Features that do
  # not map are left out (CrossMap writes them beside the output as *.unmap).
  # The output is reused while it is newer than the source and the chain.
  module Liftover
    module_function

    def gff(source, chain, dest, crossmap: ENV.fetch("CROSSMAP_PATH", "CrossMap"))
      source, chain, dest = Pathname(source), Pathname(chain), Pathname(dest)
      raise ArgumentError, "Missing #{source}" unless source.file?
      raise ArgumentError, "Missing chain #{chain}" unless chain.file?
      return dest if dest.file? && dest.mtime >= [ source.mtime, chain.mtime ].max

      partial = Pathname("#{dest}.part")
      _out, err, status = Open3.capture3(crossmap, "gff", chain.to_s, source.to_s, partial.to_s)
      raise "CrossMap failed on #{source}: #{err.lines.last(3).join.strip}" unless status.success? && partial.file?

      File.rename(partial, dest)
      dest
    end
  end
end
