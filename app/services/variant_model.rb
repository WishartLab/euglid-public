# A candidate's missense substitution, modelled on demand on its wild-type
# structure (the bioservice's /structures/mutant; docs/ARCHITECTURE.md,
# "Variant models"). Built in the background, the way AnnotatedVcfExport is,
# and kept beside the run's own files, so it goes when the submission goes
# (JobRetention: 7 days anonymous, 30 with an account):
#
#   <upload dir>/structures/allele_<id>/
#     request.json   what was asked: template, residue, substitution, fingerprint
#     building       present while a build is queued or running
#     error.json     why the last attempt was refused or failed
#     model/         the bioservice's: wt.cif, mt.cif, manifest.json
#
# `model/` is the bioservice's alone: it replaces the directory in one rename,
# so nothing of Rails' is kept inside it. Reading the status touches only these
# files, so the card can poll without asking the bioservice anything.
#
# The template is the experimental chain when one placed the residue, else the
# AlphaFold model, and only where its pLDDT at the residue is 70 or more: below
# that the residue's surroundings are placed arbitrarily, and a mutant built on
# them would look precise and mean nothing.
class VariantModel
  class Unavailable < StandardError; end

  VERSION = "v1".freeze
  BUILDING_FOR = 1.hour
  FILES = %w[wt.cif mt.cif].freeze
  RESIDUES = %w[Ala Arg Asn Asp Cys Gln Glu Gly His Ile Leu Lys Met Phe Pro Ser Thr Trp Tyr Val].freeze

  attr_reader :run, :allele_id

  def initialize(run, allele_id)
    @run = run
    @allele_id = allele_id.to_i
  end

  # What the card shows. Reads files only.
  def status_json
    # Building first: a rebuild (a refetched template) must not show the old model as current.
    return { status: "building", template: request&.fetch("template", nil) } if building?

    if ready?
      manifest = read_json(manifest_path)
      return { status: "ready", template: request&.fetch("template", nil),
               model: manifest.slice("mutation", "metrics", "protocol", "versions", "seconds", "created_at"),
               files: FILES.to_h { |f| [ f.delete_suffix(".cif"), file_url(f) ] } }
    end

    error = read_json(error_path)
    return { status: "failed", message: error["message"] } if error

    { status: "none" }
  end

  # Queues a build unless one is ready or under way. Raises Unavailable, with a
  # reason for the reader, when the variant cannot be modelled at all.
  def enqueue!
    return :building if building?

    wanted = plan
    return :ready if ready? && request&.dig("fingerprint") == wanted["fingerprint"]

    FileUtils.mkdir_p(directory)
    write_json(request_path, wanted)
    FileUtils.rm_f(error_path)
    File.write(marker_path, Time.current.utc.iso8601)
    VariantModelJob.perform_async(run.id, allele_id)
    :building
  end

  # The job's half. Errors become error.json rather than vanishing.
  def build!
    asked = request or raise Unavailable, "no model was requested for this variant"
    template = asked.fetch("template")
    BioServiceClient.model_variant(
      template: template.fetch("file"), chain: template.fetch("chain"), residue: template.fetch("residue"),
      ins_code: template["ins_code"].to_s, ref_aa: asked.fetch("ref"), alt_aa: asked.fetch("alt"),
      out_dir: model_dir, fingerprint: asked.fetch("fingerprint")
    )
    FileUtils.rm_f(error_path)
  rescue BioServiceClient::Error => e
    message = e.status == 422 && e.detail.present? ? "This variant cannot be modelled: #{e.detail}." :
                "The model could not be built. Please try again; if it fails again, the structure may not suit modelling."
    write_json(error_path, { message: message, at: Time.current.utc.iso8601 })
    Rails.logger.warn("VariantModel run #{run.id} allele #{allele_id}: #{e.message}")
  rescue Unavailable
    raise
  rescue StandardError => e
    # Anything else still leaves the reader a message, not a card that quietly resets.
    write_json(error_path, { message: "The model could not be built. Please try again.", at: Time.current.utc.iso8601 })
    Rails.logger.error("VariantModel run #{run.id} allele #{allele_id}: #{e.class}: #{e.message}")
  ensure
    FileUtils.rm_f(marker_path)
  end

  def ready? = File.file?(manifest_path) && FILES.all? { |f| File.file?(File.join(model_dir, f)) }

  def building?
    File.file?(marker_path) && File.mtime(marker_path) > BUILDING_FOR.ago
  end

  def file_path(name)
    return nil unless FILES.include?(name) && ready?

    File.join(model_dir, name)
  end

  def directory
    base = JobArtifacts.upload_dir(run.job)
    raise Unavailable, "this submission's files are no longer on disk" if base.blank?

    File.join(base, "structures", "allele_#{allele_id}")
  end

  private

  # What to model, decided from the structure card's own answer.
  def plan
    answer = VariantStructure.for(run, allele_id)&.as_json
    raise Unavailable, "this variant is not in the run" if answer.nil?
    raise Unavailable, answer["reason"].presence || "no structure shows this residue" unless answer["status"] == "resolved"

    variant = answer.fetch("variant")
    ref, alt = variant["ref"], variant["alt"]
    unless RESIDUES.include?(ref) && RESIDUES.include?(alt) && ref != alt
      raise Unavailable, "only a single amino-acid substitution (missense) is modelled"
    end

    structures = Array(answer["structures"])
    template = structures.find { |s| s["tier"] == "experimental" } ||
               structures.find { |s| s["tier"] == "predicted" }
    raise Unavailable, "no structure shows this residue" unless template

    residue = template.fetch("residue")
    if template["tier"] == "predicted" && residue["interpretable"] == false
      raise Unavailable, "AlphaFold's confidence at this residue is below 70 (pLDDT #{residue['plddt']&.round}), " \
                         "so its surroundings are not placed reliably enough to model a substitution in"
    end

    chosen = { "tier" => template["tier"], "source" => template["source"], "id" => template["id"],
               "file" => template.fetch("file"), "sha256" => template["sha256"], "chain" => residue.fetch("chain"),
               "residue" => residue.fetch("auth_seq_id").to_s, "ins_code" => residue["ins_code"].to_s }
    fingerprint = Digest::SHA256.hexdigest([ VERSION, chosen["sha256"], chosen["chain"], chosen["residue"],
                                             ref, alt ].join("|"))
    { "template" => chosen, "ref" => ref.upcase, "alt" => alt.upcase, "position" => variant["position"],
      "fingerprint" => fingerprint, "requested_at" => Time.current.utc.iso8601 }
  end

  def request = read_json(request_path)
  def model_dir = File.join(directory, "model")
  def manifest_path = File.join(model_dir, "manifest.json")
  def request_path = File.join(directory, "request.json")
  def error_path = File.join(directory, "error.json")
  def marker_path = File.join(directory, "building")

  def file_url(name)
    "/api/analysis_runs/#{run.id}/variants/#{allele_id}/structure/model/#{name}"
  end

  def read_json(path)
    File.file?(path) ? JSON.parse(File.read(path)) : nil
  rescue JSON::ParserError
    nil
  end

  def write_json(path, payload)
    tmp = "#{path}.#{SecureRandom.hex(4)}.tmp"
    File.write(tmp, JSON.generate(payload))
    File.rename(tmp, path)
  end
end
