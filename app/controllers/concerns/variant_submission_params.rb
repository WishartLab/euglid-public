# What a human variant submission says beyond its main file, read from the
# upload request: the build it was called on, the copy-number and
# structural-variant VCFs and the separate chrM VCF that join the run, and each
# person's sex and affected status (typed into the form's table, or a PED file).
#
# Every reader returns [value, error]; the error is non-nil only for input the
# submitter can fix, and is refused rather than dropped, because a sex or a
# companion file that vanished on the way in would leave a run analysed against
# a family nobody described.
module VariantSubmissionParams
  extend ActiveSupport::Concern

  # Main VCFs arrive compressed only: gzip/BGZF, or a ZIP holding one VCF. The
  # bytes are checked too (Api::JobsController#compressed_upload?); this is the
  # name.
  COMPRESSED_VCF_EXTENSIONS = %w[.gz .gzip .bgz .zip].freeze
  # Companion files (copy-number/SV, chrM) may also be plain text. They are small
  # (TCAG's per-person CNV calls are a few hundred kB) and callers such as ERDS
  # write them uncompressed, so asking for bgzip first only cost the submitter a
  # step. Api::JobsController#save_companion_file checks plain bytes are a VCF.
  COMPANION_EXTENSIONS = (COMPRESSED_VCF_EXTENSIONS + %w[.vcf]).freeze
  STRUCTURAL_EXTENSIONS = COMPANION_EXTENSIONS
  MAX_STRUCTURAL_FILES = 4
  SEXES = { "male" => PedigreeFile::MALE, "m" => PedigreeFile::MALE, "1" => PedigreeFile::MALE,
            "female" => PedigreeFile::FEMALE, "f" => PedigreeFile::FEMALE, "2" => PedigreeFile::FEMALE,
            "unknown" => nil, "" => nil, "0" => nil }.freeze
  AFFECTED = { "true" => true, "affected" => true, "yes" => true, "2" => true,
               "false" => false, "unaffected" => false, "no" => false, "1" => false,
               "unknown" => nil, "" => nil, "0" => nil, "-9" => nil }.freeze
  TRIO_ROLES = [ Sample::PROBAND, Sample::MOTHER, Sample::FATHER ].freeze

  private

  # nil means GRCh38. GRCh37 is how a submitter asks for the liftover.
  def parsed_source_build
    raw = params[:source_build].to_s.strip
    return [ nil, nil ] if raw.empty?

    build = AssemblyGuard::SOURCE_BUILDS.find { |known| known.casecmp?(raw) }
    return [ nil, "Unknown source_build #{raw.inspect}. Known: #{AssemblyGuard::SOURCE_BUILDS.join(', ')}." ] unless build

    [ build == AssemblyGuard::GRCH38 ? nil : build, nil ]
  end

  # Uploaded files under `key` (one, or several as `key[]`).
  def structural_uploads(key)
    raw = params[key]
    uploads = (raw.is_a?(Array) ? raw : [ raw ]).select { |upload| upload.respond_to?(:original_filename) }
    return [ [], nil ] if uploads.empty?
    if uploads.size > MAX_STRUCTURAL_FILES
      return [ nil, "At most #{MAX_STRUCTURAL_FILES} copy-number/structural files per person." ]
    end

    invalid = uploads.reject { |upload| companion_name?(upload) }
    if invalid.any?
      return [ nil, "Copy-number/structural files must be VCFs (.vcf, .vcf.gz, or a .zip holding one VCF): " \
                    "#{invalid.map(&:original_filename).join(', ')}" ]
    end
    [ uploads, nil ]
  end

  # The separate mitochondrial (chrM) VCF under `key`, or nil. One per main file:
  # GATK's mitochondrial mode and TCAG's pipeline write one beside each call set.
  def mitochondrial_upload(key)
    upload = params[key]
    return [ nil, nil ] unless upload.respond_to?(:original_filename)
    unless companion_name?(upload)
      return [ nil, "The chrM file must be a VCF (.vcf, .vcf.gz, or a .zip holding one VCF): #{upload.original_filename}" ]
    end
    [ upload, nil ]
  end

  def companion_name?(upload)
    COMPANION_EXTENSIONS.any? { |ext| upload.original_filename.to_s.downcase.end_with?(ext) }
  end

  # {sample name => {"sex", "affected", "family_id", "pedigree_role"}} for a single
  # file, from a PED file and the form's per-sample choices; the form's win where
  # both speak, as the narrower statement. Also returns the roles the PED derived,
  # for the caller to merge under any it was given explicitly.
  def parsed_sample_pedigree
    pedigree = {}
    if (upload = params[:pedigree_file]).respond_to?(:read)
      begin
        ped = PedigreeFile.new(upload.read.to_s.force_encoding("UTF-8").scrub, source: upload.original_filename)
      rescue PedigreeFile::Error => e
        return [ nil, "The pedigree file was refused: #{e.message}" ]
      end
      ped.sample_attributes.each do |name, attrs|
        pedigree[name] = attrs.transform_keys(&:to_s)
      end
    end

    sexes, error = json_object(:sample_sex, "sample_sex")
    return [ nil, error ] if error
    sexes.each do |name, value|
      sex, error = sex_value(value, "sample_sex for #{name}")
      return [ nil, error ] if error
      (pedigree[name.to_s] ||= {})["sex"] = sex
    end

    affected, error = json_object(:sample_affected, "sample_affected")
    return [ nil, error ] if error
    affected.each do |name, value|
      state, error = affected_value(value, "sample_affected for #{name}")
      return [ nil, error ] if error
      (pedigree[name.to_s] ||= {})["affected"] = state
    end

    [ pedigree.transform_values(&:compact).reject { |_, attrs| attrs.empty? }, nil ]
  end

  # A three-file trio's people: {role => {"sex", "affected"}}, from
  # `<role>_sex` and `<role>_affected`. A parent's sex is their role.
  def parsed_trio_people
    TRIO_ROLES.each_with_object({}) do |role, people|
      sex, error = sex_value(params[:"#{role}_sex"], "#{role}_sex")
      return [ nil, error ] if error
      implied = PedigreeFile::ROLE_SEX[role]
      if implied && sex && sex != implied
        return [ nil, "#{role}_sex is #{sex}, but a #{role} is #{implied}." ]
      end

      affected, error = affected_value(params[:"#{role}_affected"], "#{role}_affected")
      return [ nil, error ] if error

      people[role] = { "sex" => sex || implied, "affected" => affected }.compact
    end.then { |people| [ people, nil ] }
  end

  def json_object(key, label)
    raw = params[key]
    return [ {}, nil ] if raw.blank?

    value = raw.is_a?(String) ? JSON.parse(raw) : raw.to_unsafe_h
    return [ nil, "#{label} must be a JSON object of {sample name => value}" ] unless value.is_a?(Hash)

    [ value.to_h { |name, v| [ name.to_s.strip, v ] }.reject { |name, _| name.empty? }, nil ]
  rescue JSON::ParserError
    [ nil, "#{label} must be a JSON object of {sample name => value}" ]
  end

  def sex_value(raw, label)
    key = raw.to_s.strip.downcase
    return [ SEXES[key], nil ] if SEXES.key?(key)

    [ nil, "#{label} must be male, female or unknown, not #{raw.inspect}." ]
  end

  def affected_value(raw, label)
    return [ raw, nil ] if raw == true || raw == false

    key = raw.to_s.strip.downcase
    return [ AFFECTED[key], nil ] if AFFECTED.key?(key)

    [ nil, "#{label} must be affected, unaffected or unknown, not #{raw.inspect}." ]
  end
end
