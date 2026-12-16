# Stands in for the bioservice's POST /process/vcf-normalize, which runs bcftools
# on the pipeline host. Rails specs test what Rails does with the answer; the
# bcftools behaviour itself is tested in bioservice/tests/test_vcf_normalize.py.
module VcfNormalizationStub
  # Writes the normalization.json the bioservice would, naming `output` as the
  # normalized file — by default the single input, which is what normalizing an
  # already-split, left-aligned file produces. The status follows the request
  # unless given; `receipt_extra` adds what the bioservice reports beyond a plain
  # split (liftover, gvcf, structural, sex_check). Returns the received requests.
  def stub_vcf_normalization(output: nil, status: nil, sample_roles: nil, receipt_extra: {})
    requests = []
    allow(BioServiceClient).to receive(:normalize_vcf) do |**request|
      requests << request
      run_status = status || (request[:check_ref] == false ? VcfNormalizer::SPLIT_ONLY : VcfNormalizer::FAIL_CLOSED)
      FileUtils.mkdir_p(request[:work_dir])
      manifest = {
        "schema_version" => 1,
        "normalized_path" => (output || request[:inputs].first[:path]).to_s,
        "status" => run_status,
        "receipt" => { "status" => run_status, "bcftools" => "1.21", "reference" => request[:reference],
                       "command" => "bcftools norm -m -any", "degraded" => [], "seconds" => 0.01,
                       **receipt_extra }
      }
      manifest["sample_roles"] = sample_roles if sample_roles
      path = File.join(request[:work_dir], "normalization.json")
      File.write(path, JSON.generate(manifest))
      { "success" => true, "manifest_path" => path }
    end
    requests
  end
end

RSpec.configure { |config| config.include VcfNormalizationStub }
