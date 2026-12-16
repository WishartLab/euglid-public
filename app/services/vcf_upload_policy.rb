class VcfUploadPolicy
  def self.max_bytes
    ENV.fetch("MAX_VCF_UPLOAD_BYTES", 10 * 1024**3).to_i
  end

  # Ceiling on what the one VCF in a ZIP may expand to. A ZIP's own size record
  # is not trusted (UploadArchive.extract_entry! counts written bytes), so
  # this is the guard against a small archive that inflates without bound.
  def self.max_uncompressed_bytes
    ENV.fetch("MAX_UNCOMPRESSED_VCF_BYTES", 50 * 1024**3).to_i
  end

  # Data lines an other-eukaryote VCF may hold; the bioservice refuses a file
  # past it while reading the first records, before normalization and SnpEff.
  # Measured on Ensembl Plants' Arabidopsis catalogue (12.9 M records): about
  # 2 h and 52 GB of result pages, and every filter re-reads every row, so the
  # default of 20 M keeps a worst case near 3 h and 75 GB. The human pipeline
  # has no record cap.
  def self.eukaryote_max_records
    ENV.fetch("EUKARYOTE_VCF_MAX_RECORDS", 20_000_000).to_i
  end

  # A submission's files arrive in one request, and the proxy in front of Rails
  # limits the request, so a three-file trio is measured on its total rather
  # than file by file. Returns nil when the sizes fit.
  def self.too_large_message(sizes)
    sizes = Array(sizes)
    total = sizes.sum
    return nil if total <= max_bytes

    what = sizes.size > 1 ? "These #{sizes.size} files total" : "This file is"
    "#{what} #{human(total)}, over the upload limit of #{human(max_bytes)} " \
      "(#{max_bytes} bytes) for one submission."
  end

  def self.human(bytes) = ActiveSupport::NumberHelper.number_to_human_size(bytes, precision: 3)
  private_class_method :human
end
