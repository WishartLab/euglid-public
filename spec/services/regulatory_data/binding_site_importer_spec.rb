require "rails_helper"

RSpec.describe RegulatoryData::BindingSiteImporter do
  let(:genome) { create(:genome) }

  it "places TFLink sites on the genome's chromosomes by UCSC name and their factor by UniProt or symbol" do
    create(:chromosome, genome: genome, chr_accession: "NT_033779.5", name: "2L", ucsc_name: "chr2L", sequence_length: 23_513_712)
    create(:chromosome, genome: genome, chr_accession: "NC_004354.4", name: "X", ucsc_name: nil, sequence_length: 23_542_271)
    create(:gene, genome: genome, symbol: "su(Hw)", gene_id: 41_946, uniprot_accession: "P08970")
    create(:gene, genome: genome, symbol: "tin", gene_id: 42_100)
    gff = Tempfile.new([ "sites", ".gff3" ])
    gff.write(<<~GFF)
      ##gff-version 3
      chr2L\tTFLink_from_JASPAR\tTF_binding_site\t19450\t19470\t.\t+\t.\tID=TFLinkLS1;Name=su(Hw);Note=P08970
      chrX\tTFLink_from_REDfly\tTF_binding_site\t100\t120\t.\t.\t.\tID=TFLinkSS2;Name=tin;Note=Q00000
      chr3R\tTFLink_from_JASPAR\tTF_binding_site\t5\t9\t.\t-\t.\tID=TFLinkLS3;Name=tin;Note=P22711
      chr2L\tTFLink_from_ORegAnno\tTF_binding_site\t7\t9\t.\t+\t.\tID=TFLinkSS4;Name=nobody;Note=Q99999
    GFF
    gff.close

    stats = described_class.new(genome: genome, gff_paths: [ gff.path ]).run!

    expect(stats).to have_attributes(sites: 2, factors: 2, unknown_chromosome: 1, unknown_factor: 1)
    expect(RegulatoryBindingSite.order(:start).pluck(:ncbi_gene_id, :chromosome_accession, :start, :stop, :strand, :method))
      .to eq([ [ 42_100, "NC_004354.4", 100, 120, nil, "REDfly" ], [ 41_946, "NT_033779.5", 19_450, 19_470, "+", "JASPAR" ] ])
  end
end
