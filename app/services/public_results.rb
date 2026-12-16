# Results anyone may open, read-only: the published examples (ExampleResult) and
# the stored runs of the sample inputs (SampleReplay). One predicate, so the read
# exception, retention, sharing and saved-filter rules cannot drift apart.
module PublicResults
  module_function

  def public_job?(job) = ExampleResult.public_job?(job) || SampleReplay.stored?(job)
end
