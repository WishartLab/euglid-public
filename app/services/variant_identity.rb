# A VCF record's identity as bioservice/tools/record_ids.py writes it into the
# ID column (`chr20|63413555|C|T|.`, END last where the allele is symbolic), and
# the run's allele it names. Exomiser, AnnotSV and stranger carry the ID back, and
# it gives the allele hash exactly as VcfTableIngester#parse_row and
# #variant_end computed it, so matching an answer to an allele is a lookup and
# never a second normalization.
module VariantIdentity
  module_function

  # [chrom, pos, ref, alt, end or nil]; nil for an ID that is not one.
  def parse(vcf_id)
    chrom, pos, ref, alt, stop = vcf_id.to_s.split("|", -1)
    return nil if alt.blank? || Integer(pos, exception: false).nil?

    [ chrom, Integer(pos), ref, alt, (Integer(stop, exception: false) unless stop == ".") ]
  end

  # { ID => allele id } for the IDs that name one of `run`'s alleles.
  def allele_ids(run, ids)
    hashes = ids.each_with_object({}) do |id, out|
      chrom, pos, ref, alt, stop = parse(id)
      accession = chrom && Grch38Contigs.accession_for(chrom) or next
      positioned_by_end = alt.start_with?("<") || alt.include?("[") || alt.include?("]")
      end_pos = positioned_by_end && stop ? stop : pos + [ ref.length, alt.length ].max - 1
      out[Allele.canonical_hash(assembly_accession: run.assembly_accession, chromosome_accession: accession,
                                pos: pos, ref: ref, alt: alt, end_pos: end_pos)] = id
    end
    found = {}
    hashes.keys.each_slice(5_000) do |slice|
      Allele.where(allele_hash: slice)
            .where(id: run.run_variants.select(:allele_id))
            .pluck(:allele_hash, :id).each { |hash, id| found[hashes[hash]] = id }
    end
    found
  end
end
