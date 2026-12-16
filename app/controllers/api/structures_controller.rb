# Serves the public structure files the bioservice cached (PDB entries,
# AlphaFold DB models and their predicted aligned error) from this origin, so a
# visitor's browser never contacts PDBe or EBI itself (docs/SECURITY.md).
#
# Public like the files themselves: they are the same for every visitor and
# carry nothing about a submission. Only files already in the cache are served;
# this route cannot make the bioservice fetch anything.
class Api::StructuresController < Api::BaseController
  TYPES = {
    "entry.cif" => "chemical/x-mmcif",
    "model.cif" => "chemical/x-mmcif",
    "pae.json" => "application/json"
  }.freeze

  SOURCES = %w[pdb afdb].freeze
  MODEL = /\A[A-Za-z0-9][A-Za-z0-9_-]{0,63}\z/

  # GET /api/structures/:source/:model/:file
  def show
    # The route constraints bound every segment too; checked again here so the
    # guard does not depend on how the route is written.
    source = SOURCES.find { |s| s == params[:source] }
    file = TYPES.keys.find { |f| f == params[:file] }
    model = params[:model].to_s
    return head :not_found unless source && file && MODEL.match?(model)

    root = File.realpath(ProteinStructures.cache_root)
    path = File.realpath(File.join(root, source, model, file))
    # Refuses a symlink inside the cache that leads out of it.
    return head :not_found unless path.start_with?("#{root}/") && File.file?(path)

    expires_in 1.day, public: true
    send_file path, type: TYPES.fetch(file), disposition: "inline"
  rescue Errno::ENOENT, Errno::ENOTDIR
    head :not_found
  end
end
