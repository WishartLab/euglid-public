module EukaryoteArtifactHelpers
  def reference_bundle(root)
    file = File.join(root, "reference_manifest.json")
    File.write(file, "{}")
    VariantReferenceBundle.create!(genome: create(:genome, accession_number: "GCF_000146045.2"),
      assembly_accession: "GCF_000146045.2", annotation_release: "test-1", status: "ready",
      digest: "a" * 64, manifest_path: file,
      metadata: { "organism" => "Yeast", "sources" => [ { "name" => "known", "fields" => [ "AF" ] } ] })
  end

  # A published result as the pipeline writes it: manifest, annotated VCF and index,
  # summaries, and the Parquet table parts the bioservice queries (placeholders here:
  # Rails only checks they exist; their contents are the bioservice's tests).
  # `schema: 1` writes a result from before the tables, with JSON pages.
  def publish_eukaryote_artifacts(job, root, total: 1, schema: 2)
    upload = File.join(root, job.job_id)
    dir = File.join(upload, "eukaryote")
    FileUtils.mkdir_p(dir)
    File.write(File.join(upload, "input.vcf"), "fixture")
    files = { "vcf" => "annotated.vcf.gz", "index" => "annotated.vcf.gz.csi", "density" => "density.json", "genes" => "genes.json" }
    files.each_value { |name| File.write(File.join(dir, name), "{}") }
    File.write(File.join(dir, "density.json"), { "I" => [ total ] + [ 0 ] * 99 }.to_json)
    manifest = { "schema_version" => schema, "reference" => { "bundle_digest" => job.variant_reference_bundle.digest,
      "assembly_accession" => "GCF_000146045.2", "contigs" => { "I" => 300 } }, "total" => total,
      "pages" => total.zero? ? 0 : (total / 100.0).ceil, "page_size" => 100, "samples" => [ "plant" ], "files" => files,
      "counts" => { "impact" => { "HIGH" => total } }, "receipt" => { "command" => [ "/private/reference.fa" ] } }
    if schema == 2
      FileUtils.mkdir_p([ File.join(dir, "tables", "variants"), File.join(dir, "tables", "transcripts") ])
      parts = { "variants" => [ "tables/variants/part_000.parquet" ], "transcripts" => [ "tables/transcripts/part_000.parquet" ] }
      (parts.values.flatten + [ "tables/genes.parquet" ]).each { |name| File.write(File.join(dir, name), "PAR1") }
      manifest["tables"] = { "version" => 1, "parts" => parts, "genes" => "tables/genes.parquet", "consequence_terms" => [] }
    else
      FileUtils.mkdir_p([ File.join(dir, "pages"), File.join(dir, "details") ])
      File.write(File.join(dir, "pages", "0.json"), [ { "ordinal" => 0 } ].to_json)
    end
    path = File.join(dir, "manifest.json")
    File.write(path, manifest.to_json)
    job.update!(genome_file_path: File.join(upload, "input.vcf"), variant_manifest_path: path)
    path
  end

  def publish_eukaryote_map(job, root, count: 2, schema: 2)
    path = publish_eukaryote_artifacts(job, root, total: count, schema: schema)
    dir = File.dirname(path)
    genes = [ { "id" => "g1", "name" => "GENE1", "contig" => "I", "start" => 1, "end" => 20,
                "strand" => -1, "variant_count" => count, "filter_gene" => "g1" },
              { "id" => "g2", "name" => "GENE2", "contig" => "I", "start" => 100, "end" => 140,
                "strand" => 1, "variant_count" => 0, "filter_gene" => "g2" } ]
    FileUtils.mkdir_p(File.join(dir, "map_genes"))
    File.write(File.join(dir, "map_genes", "0.json"), genes.to_json)
    File.write(File.join(dir, "reference_genes.json"), genes.to_json)
    index = { "schema_version" => schema, "gene_count" => 2, "affected_gene_count" => 1, "unmapped_gene_annotations" => 0,
              "gene_pages" => [ { "file" => "map_genes/0.json", "contig" => "I", "start" => 1, "end" => 140 } ] }
    File.write(File.join(dir, "genome_map.json"), index.to_json)
    manifest = JSON.parse(File.read(path))
    manifest["reference"]["contigs"]["I"] = [ 300, count + 1 ].max
    manifest["reference"]["contigs"]["II"] = 500
    manifest["counts"] = { "impact" => { "HIGH" => (count / 2.0).ceil, "MODIFIER" => count / 2 } }
    manifest["files"].merge!("genome_map" => "genome_map.json", "reference_genes" => "reference_genes.json")
    File.write(path, manifest.to_json)
    path
  end

  # Answers BioServiceClient.eukaryote_result with `answers[op]` (a value, or a block
  # given the job, filters and params) and records every call for assertions.
  def stub_eukaryote_results(answers = {})
    calls = []
    allow(BioServiceClient).to receive(:eukaryote_result) do |op, job, filters: {}, **params|
      calls << { op: op, job_id: job.job_id, filters: filters, params: params }
      answer = answers.fetch(op) { raise "unexpected eukaryote_result #{op}" }
      answer.respond_to?(:call) ? answer.call(job, filters, params) : answer
    end
    calls
  end
end
