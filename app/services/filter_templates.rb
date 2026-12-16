# The shipped filter cascades, by name.
#
# Four exist and they answer different questions, which is why they are separate
# artifacts rather than one set with options:
#
#   rare_disease     EUGLID's opinionated default. Evaluable on any annotated VCF.
#   newgs_snv        The published NeWGS eMethods, reproduced verbatim. Reports
#                    NOT EVALUATED on input lacking the fields it names, which is
#                    the honest answer for input the published methods cannot be
#                    applied to.
#   giab_benchmark   The default, plus the QC evidence GIAB's own VCFs carry.
#   cnv              The copy-number counterpart. Separate rather than extra
#                    passes on the default, for the same reason giab_benchmark is:
#                    every field it names comes from the structural catalogs, so
#                    folding it in would make an ordinary annotated VCF report NOT
#                    EVALUATED on passes that were never about it.
#   newgs_cnv        The published NeWGS CNV methods. Distinct from `cnv` in the
#                    same way `newgs_snv` is from `rare_disease`: `cnv` filters on
#                    the population catalogs EUGLID loads, `newgs_cnv` filters on
#                    TCAG's own internal-cohort frequencies, which arrive in the
#                    file and cannot be substituted.
#
# A FilterSet's `definition_hash` is what lets a published run name exactly what
# it ran, so a template is never edited in place to mean something new — a
# changed cascade is a new version or a new name. That is also why the GIAB
# variant is its own template rather than an addition to the default: `platforms`
# and `difficultregion` exist only in GIAB's files, and putting them in the
# generic default would make every ordinary VCF report NOT EVALUATED on all three
# passes.
module FilterTemplates
  class UnknownTemplate < StandardError; end

  DEFAULT = "rare_disease".freeze
  # Named because cascade selection reads it: a run holding copy-number calls
  # gets this one *as well as* an SNV cascade, not instead of one.
  CNV = "cnv".freeze

  # The cascades that filter copy-number calls. A submitter naming one of these is
  # not replacing their SNV cascade with it — the two answer different questions
  # over different rows — so selection puts it in the CNV slot and leaves the
  # sequence cascade at its default.
  CNV_TEMPLATES = [ CNV, "newgs_cnv" ].freeze

  NAMES = {
    "rare_disease" => "RareDiseaseCascade",
    "newgs_snv" => "NewgsSnvCascade",
    "giab_benchmark" => "GiabBenchmarkCascade",
    "cnv" => "CnvCascade",
    "newgs_cnv" => "NewgsCnvCascade"
  }.freeze

  # What each cascade is, in the words a submitter choosing one needs.
  #
  # Here rather than in the upload form, because the vocabulary is already here
  # and a second copy in JavaScript is a second thing to forget. `kind` is what
  # decides the slot: a copy-number cascade runs *alongside* the sequence one
  # rather than instead of it, and a form that presented all five as alternatives
  # would be describing something the pipeline does not do.
  CATALOG = {
    DEFAULT => {
      label: "Rare disease", kind: :snv, default: true,
      summary: "Three passes, strict to relaxed, ending with splice and synonymous " \
               "variants. The general-purpose cascade; use it unless replaying a paper."
    },
    "newgs_snv" => {
      label: "NeWGS sequence cascade", kind: :snv,
      summary: "The published neonatal WGS method, pass for pass. Needs VQSLOD, " \
               "which a benchmark VCF does not carry — pass 3 reports NOT EVALUATED without it."
    },
    "giab_benchmark" => {
      label: "GIAB benchmark", kind: :snv, requires_info: %w[platforms difficultregion],
      summary: "For GIAB's own files: filters on `platforms` and `difficultregion`, " \
               "which exist in no other VCF."
    },
    CNV => {
      label: "Copy number", kind: :cnv,
      summary: "Population frequency, gene overlap and ClinGen dosage over copy-number calls."
    },
    "newgs_cnv" => {
      label: "NeWGS copy-number cascade", kind: :cnv, offered: false,
      summary: "The published CNV method: three passes over a TCAG-style CNV report."
    }
  }.freeze

  module_function

  # Name, label and summary for each cascade, for a caller that has to offer a
  # choice. Anything in NAMES without an entry is described by its own key rather
  # than omitted — a template that exists and cannot be chosen is worse than one
  # described plainly.
  #
  # `requires_info` names the INFO fields a cascade filters on that only some
  # files carry: the Human VCF form offers it only for a file whose header
  # declares them all, so nobody picks GIAB's cascade for an ordinary VCF and gets
  # three NOT EVALUATED passes. `offered: false` keeps a cascade off the form
  # altogether: the NeWGS copy-number cascade reads a TCAG CNV report's internal
  # frequencies, which arrive only in an annotated table, and the site refuses
  # tables (Api::JobsController::ANNOTATED_TABLES_REFUSED). Both stay available to
  # the API and rake tasks that replay the published methods.
  def catalog
    NAMES.keys.map do |name|
      entry = CATALOG[name] || { label: name.tr("_", " "), kind: cnv?(name) ? :cnv : :snv }
      { "name" => name, "label" => entry[:label], "summary" => entry[:summary],
        "kind" => entry[:kind].to_s, "default" => entry[:default] == true,
        "requires_info" => Array(entry[:requires_info]), "offered" => entry.fetch(:offered, true) }
    end
  end

  def fetch(name)
    key = name.to_s.presence || DEFAULT
    const_name = NAMES.fetch(key) do
      raise UnknownTemplate, "unknown template #{key.inspect} — known: #{NAMES.keys.join(', ')}"
    end
    const_get(const_name)
  end

  def names = NAMES.keys

  def cnv?(name) = CNV_TEMPLATES.include?(name.to_s)

  # Idempotently create/refresh a template's FilterSets; returns them in cascade
  # order for PassRunner. Shared so the three templates cannot drift on how a set
  # is versioned or when it is considered changed.
  def upsert!(passes)
    passes.map do |p|
      fs = FilterSet.find_or_initialize_by(name: p[:name], version: p[:version])
      fs.definition = p[:definition]
      fs.description = p[:description]
      fs.save! if fs.changed? || fs.new_record?
      { filter_set: fs, label: p[:label] }
    end
  end
end
