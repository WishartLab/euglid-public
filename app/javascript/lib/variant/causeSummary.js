// "Is this the cause?": six points a researcher needs before calling a variant
// the cause of the patient's disease, read from the evidence EUGLID already
// holds (docs/VARIANT_PIPELINE.md, §9ab). Nothing here decides anything: each
// point says what is established, what is only suggested, what argues against,
// and what nobody has looked at, so the reviewer can see how far the case is
// from a conclusion.
//
// Statuses: "met" (established), "partial" (suggested or only partly shown),
// "against" (the evidence points the other way) and "unknown" (not assessed).

import { megabases, regionsAt, updLabel } from "./homozygosity.js";
import { parentProblem } from "./familyCheck.js";
import { callPoint } from "./callConfidence.js";

const PATHOGENIC_SIDE = [ "pathogenic", "likely_pathogenic" ];
const BENIGN_SIDE = [ "likely_benign", "benign" ];
const STRONG_VALIDITY = [ "definitive", "strong" ];
const MODERATE_VALIDITY = [ "moderate", "supportive" ];
const WEAK_VALIDITY = [ "limited", "disputed", "disputed evidence", "refuted", "refuted evidence",
                        "no known disease relationship" ];
// OMIM's unqualified links (OmimGenemap#status): anything else is provisional,
// a susceptibility, a non-disease, or placed by linkage or association only.
const OMIM_CONFIRMED = [ "molecular basis known", "contiguous gene syndrome" ];
const GRADED_SOURCES = { clingen_validity: "ClinGen", gencc: "GenCC", g2p: "G2P" };
const TRANS = [ "trans_confirmed", "trans_phased" ];
const SV_TYPE_LABEL = { INS: "an insertion", INV: "an inversion", BND: "a breakend", TRA: "a translocation",
                        DEL: "a deletion", DUP: "a duplication", CNV: "a copy-number change" };

export const STATUS_LABEL = { met: "Established", partial: "Partly", against: "Against", unknown: "Not assessed" };

const label = (value) => {
  const text = String(value || "").toLowerCase();
  if (text === "vus" || text === "uncertain_significance") return "of uncertain significance";
  return text.replace(/_/g, " ");
};

const truncate = (text, length = 180) => {
  const value = String(text || "").trim();
  return value.length > length ? `${value.slice(0, length - 1)}…` : value;
};

function criterionWhy(evidence) {
  if (!evidence) return "";
  if (typeof evidence === "string") return evidence;
  return evidence.why || "";
}

// 1. Is the variant itself pathogenic?
function classification(row, annotation) {
  const reviewed = row.assessment?.classification;
  if (reviewed) {
    const status = PATHOGENIC_SIDE.includes(reviewed) ? "met" : "against";
    return { status, text: `A reviewer classified it ${label(reviewed)}.` };
  }
  const suggested = annotation.acmg_classification || annotation.cnv_classification;
  if (!suggested && annotation.str_status) {
    const range = `${annotation.str_repeat_units || "?"} repeats; normal up to ${annotation.str_normal_max ?? "?"}, pathogenic from ${annotation.str_pathologic_min ?? "?"}`;
    if (annotation.str_status === "full_mutation") {
      return { status: "partial", text: `stranger: a full mutation for ${annotation.str_disease || "its disease"} (${range}); no reviewer has confirmed it.` };
    }
    if (annotation.str_status === "pre_mutation") {
      return { status: "unknown", text: `stranger: a pre-mutation for ${annotation.str_disease || "its disease"} (${range}).` };
    }
    return { status: "against", text: `stranger: normal length for ${annotation.str_disease || "its locus"} (${range}).` };
  }
  // A deletion or duplication AnnotSV ranked and EUGLID's scorer did not.
  if (!suggested && annotation.annotsv_class) {
    const status = PATHOGENIC_SIDE.includes(annotation.annotsv_class) ? "partial"
      : BENIGN_SIDE.includes(annotation.annotsv_class) ? "against" : "unknown";
    return { status, text: `AnnotSV ranks it ${label(annotation.annotsv_class)} (class ${annotation.annotsv_acmg_class}); EUGLID's ClinGen scorer did not score this record, and no reviewer has confirmed it.` };
  }
  if (!suggested && annotation.annotsv_sv_type) {
    const type = annotation.annotsv_sv_type;
    const what = annotation.annotsv_breakend ? "a breakend pair" : SV_TYPE_LABEL[type] || "this kind of SV";
    const read = annotation.annotsv_breakend && [ "DEL", "DUP" ].includes(type)
      ? ` AnnotSV reads it as ${SV_TYPE_LABEL[type]}, but a breakend pair is not a copy-number observation.` : "";
    const known = annotation.annotsv_pathogenic?.phenotypes?.length
      ? ` It matches a known pathogenic one (${truncate(annotation.annotsv_pathogenic.phenotypes.join("; "), 120)}).` : "";
    return { status: "unknown", text: `Not classified: no published scorer classifies ${what} (AnnotSV ranks deletions and duplications only).${read}${known}` };
  }
  if (!suggested) return { status: "unknown", text: "Not classified yet." };
  const criteria = (annotation.acmg_criteria || []).slice(0, 6).join(", ");
  const basis = criteria ? ` (${criteria})` : "";
  // AnnotSV's own ranking of the same deletion or duplication, as a cross-check.
  const second = annotation.cnv_classification && annotation.annotsv_class
    ? (annotation.annotsv_class === annotation.cnv_classification
      ? " AnnotSV's ranking agrees."
      : ` AnnotSV's ranking says ${label(annotation.annotsv_class)}.`)
    : "";
  if (PATHOGENIC_SIDE.includes(suggested)) {
    return { status: "partial", text: `EUGLID suggests ${label(suggested)}${basis}; no reviewer has confirmed it.${second}` };
  }
  if (BENIGN_SIDE.includes(suggested)) {
    return { status: "against", text: `EUGLID suggests ${label(suggested)}${basis}.${second}` };
  }
  return { status: "unknown", text: `EUGLID suggests ${label(suggested)}${basis}: not enough evidence either way.${second}` };
}

// The genes an insertion, inversion or breakend disrupts, by AnnotSV: those its
// breakpoints fall in. The bioservice keeps only those for such an SV and counts
// the genes it holds whole, which it leaves intact.
function disruptedGenes(annotation) {
  return (annotation.annotsv_genes || []).filter((gene) => gene.location !== "txStart-txEnd");
}

function svGeneDisease(annotation) {
  if (!annotation.annotsv_breakend && [ "DEL", "DUP" ].includes(annotation.annotsv_sv_type)) return null;
  const disrupted = disruptedGenes(annotation);
  if (!disrupted.length) {
    const whole = annotation.annotsv_genes_whole;
    if (!whole) return null;
    return { status: "unknown", text: `Its breakpoints fall in no gene; the ${whole === 1 ? "gene" : `${whole} genes`} inside it ${whole === 1 ? "is" : "are"} left whole (AnnotSV).` };
  }
  const named = (gene) => {
    const grades = gene.gencc?.length ? `GenCC ${gene.gencc.join(", ")}` : gene.morbid ? "OMIM morbid" : "no disease link";
    const disease = gene.gencc_disease || gene.omim_phenotype;
    return `${gene.gene} (${[ grades, disease ? truncate(disease, 80) : null ].filter(Boolean).join(": ")})`;
  };
  const graded = (gene) => (gene.gencc || []).map((grade) => grade.toLowerCase());
  const listed = disrupted.slice(0, 3).map(named).join(", ");
  if (disrupted.some((gene) => graded(gene).some((grade) => STRONG_VALIDITY.includes(grade)))) {
    return { status: "met", text: `It lands in ${listed} (AnnotSV).` };
  }
  if (disrupted.some((gene) => gene.morbid || graded(gene).length)) {
    return { status: "partial", text: `It lands in ${listed}, without a definitive or strong curation (AnnotSV).` };
  }
  return { status: "unknown", text: `It lands in ${listed}; no disease is linked to ${disrupted.length === 1 ? "it" : "them"} (AnnotSV).` };
}

// The first two OMIM phenotypes, with their inheritance; gene-prefixed when a
// call spans several genes.
function omimNamed(entries, withGene = false) {
  return entries.slice(0, 2).map((entry) => {
    const moi = entry.inheritance?.length ? ` (${entry.inheritance.join(", ")})` : "";
    return `${withGene && entry.gene ? `${entry.gene}: ` : ""}${entry.name}${moi}`;
  }).join("; ");
}

// 2. Is the gene known to cause disease?
function geneDisease(row, annotation) {
  const evidence = annotation.gene_evidence || {};
  const graded = Object.entries(GRADED_SOURCES).flatMap(([ source, name ]) => {
    const grades = (evidence[source]?.classifications || []).filter(Boolean);
    return grades.length ? [ { name, grades } ] : [];
  });
  const all = graded.flatMap(({ grades }) => grades.map((grade) => grade.toLowerCase()));
  const listed = graded.map(({ name, grades }) => `${name}: ${grades.slice(0, 3).join(", ")}`).join(" · ");
  const disease = annotation.exomiser_disease?.name ? ` Exomiser matched it to ${annotation.exomiser_disease.name}.` : "";

  if (all.some((grade) => STRONG_VALIDITY.includes(grade))) return { status: "met", text: `${listed}.${disease}` };
  if (all.some((grade) => MODERATE_VALIDITY.includes(grade))) {
    return { status: "partial", text: `Moderate evidence only (${listed}).${disease}` };
  }
  if (all.length && all.every((grade) => WEAK_VALIDITY.includes(grade))) {
    return { status: "against", text: `The curated link is weak or disputed (${listed}).${disease}` };
  }
  // OMIM is loaded only where the lab holds its licence; without it
  // `omim_phenotypes` is absent and the HPO/CGD line below answers as before.
  const omim = (annotation.omim_phenotypes || []).filter((entry) => entry.status !== "non-disease");
  const confirmed = omim.filter((entry) => OMIM_CONFIRMED.includes(entry.status));
  const spanning = annotation.cnv_classification || annotation.annotsv_sv_type;
  if (!spanning && confirmed.length) {
    return { status: "partial", text: `OMIM: ${omimNamed(confirmed)}, molecular basis known; no graded curation.${disease}` };
  }
  if (!spanning && omim.length) {
    const kinds = [ ...new Set(omim.map((entry) => entry.status)) ].join(", ");
    return { status: "partial", text: `OMIM lists it only as ${kinds}: ${omimNamed(omim)}; no graded curation.${disease}` };
  }
  if (evidence.hpo_gene_disease || evidence.cgd) {
    return { status: "partial", text: `Linked to a disease in OMIM or CGD, without a graded curation.${disease}` };
  }
  if (annotation.cnv_classification) {
    const genes = [ ...new Set(confirmed.map((entry) => entry.gene)) ];
    if (genes.length) {
      return { status: "unknown", text: `OMIM links a disease to ${genes.length === 1 ? "1 gene" : `${genes.length} genes`} in the call (${omimNamed(confirmed, true)}${confirmed.length > 2 ? ", …" : ""}); the ClinGen dosage sections below say whether the copy change matters.` };
    }
    return { status: "unknown", text: "Gene–disease curation is not summarised for copy-number calls; the ClinGen dosage sections below cover the genes in the call." };
  }
  const sv = annotation.annotsv_sv_type && svGeneDisease(annotation);
  if (sv) return sv;
  return { status: "unknown", text: "No disease is linked to this gene in the loaded sources." };
}

// 3. Does the disease match the patient specifically?
function phenotype(row, annotation) {
  const recorded = "phenotype_match" in annotation || "exomiser_rank" in annotation;
  const sections = annotation.cnv_score_sections || {};
  // Section 5 carries the 4A-4D level it weighed the phenotype on (ClingenCnvScore).
  const weighed = [ "5A", "5B", "5C" ].map((code) => sections[code]?.weight).find(Boolean);
  if (annotation.cnv_classification && weighed) {
    if (weighed === "4A" || weighed === "4B") return { status: "met", text: `Highly specific for the genes in the call (ClinGen ${weighed}).` };
    if (weighed === "4C") return { status: "partial", text: "Consistent with the genes in the call, but not specific (ClinGen 4C)." };
    return { status: "against", text: "Not what the genes in the call are expected to cause (ClinGen 4D)." };
  }
  if ((annotation.acmg_criteria || []).includes("PP4")) {
    const why = criterionWhy(annotation.acmg_evidence?.PP4);
    return { status: "met", text: `PP4 is met${why ? `: ${truncate(why)}` : "."}` };
  }
  if (!recorded) return { status: "unknown", text: "No phenotype was recorded for this patient." };
  const reason = annotation.acmg_not_evaluated?.PP4;
  if (reason && /overlaps/.test(reason)) return { status: "partial", text: `Overlaps, but not specific: ${truncate(reason)}` };
  return { status: "against", text: reason ? `Not specific: ${truncate(reason)}` : "The patient's phenotype does not point to this gene." };
}

// 4. Does it fit the family? Inheritance first, then whatever a run of
// homozygosity or a UPD region adds: a homozygote inside an isodisomy needs only
// one carrier parent, which the trio's inheritance label cannot say.
function family(row, run) {
  const proband = (row.calls || []).find((call) => call.pedigree_role === "proband");
  const problem = parentProblem(run);
  if (problem && row.inheritance && row.inheritance !== "unknown") {
    return { status: "unknown", text: `The family check found that ${problem}, so this variant's inheritance cannot be relied on.` };
  }
  const answer = familyFit(row, run, proband);
  const balance = balanceNote(proband);
  if (!balance) return answer;
  const status = balance.doubtsGenotype && answer.status === "met" ? "partial" : answer.status;
  return { status, text: `${answer.text} ${balance.text}` };
}

// A heterozygote's alt reads sit near half its depth, a homozygote's near all of
// it. Well outside those bands the genotype the family reasoning rests on is in
// doubt: low on a heterozygote reads as a possible mosaic (a post-zygotic de novo
// is still de novo, so the answer stands), high as a homozygote the caller
// called heterozygous, and low on a homozygote as a heterozygote. Noted here, not
// filtered: the default cascade keeps mosaic calls the published one drops.
function balanceNote(proband) {
  const vaf = Number(proband?.vaf);
  if (!proband || proband.vaf == null || !Number.isFinite(vaf)) return null;
  const shown = vaf.toFixed(2);
  if (proband.zygosity === "het" && vaf < 0.25) {
    return { doubtsGenotype: false, text: `Allele balance ${shown} is below the 0.25 a heterozygote shows: possibly mosaic, or an artefact.` };
  }
  if (proband.zygosity === "het" && vaf > 0.75) {
    return { doubtsGenotype: true, text: `Allele balance ${shown} is above 0.75: possibly homozygous, called heterozygous.` };
  }
  if ([ "hom_alt", "hemi" ].includes(proband.zygosity) && vaf < 0.85) {
    return { doubtsGenotype: true, text: `Allele balance ${shown} is below the 0.85 a homozygote shows: possibly heterozygous.` };
  }
  return null;
}

function familyFit(row, run, proband) {
  const answer = inheritanceFit(row, run);
  const { roh, upd } = regionsAt(run, row.chrom, row.pos);
  const homozygous = [ "hom_alt", "hemi" ].includes(proband?.zygosity) || row.inheritance === "hom_recessive";
  if (upd) {
    const where = `${upd.chrom} ${updLabel(upd)} (upd)`;
    if (homozygous && String(upd.type || "").includes("iso")) {
      return { status: "met", text: `Homozygous inside a ${where}: two copies of one parent's chromosome, so one carrier parent suffices.` };
    }
    return { ...answer, text: `${answer.text} It lies inside a ${where}.` };
  }
  if (roh && homozygous) {
    return { ...answer, text: `${answer.text} It lies in a ${megabases(roh.length)} run of homozygosity.` };
  }
  return answer;
}

function inheritanceFit(row, run) {
  const samples = run?.samples || [];
  const parent = (role) => samples.find((sample) => sample.pedigree_role === role);
  const inheritedFrom = (who, sample) => {
    if (sample?.affected === true) return { status: "met", text: `Inherited from the ${who}, who is affected.` };
    if (sample?.affected === false) {
      return { status: "against", text: `Inherited from the ${who}, who is unaffected: it fits only with a second hit or reduced penetrance.` };
    }
    return { status: "partial", text: `Inherited from the ${who}, whose affected status was not given.` };
  };

  // A pair in trans fits a recessive gene. A pair whose phase is unknown says
  // less than the variant's own inheritance, so it only answers when that
  // inheritance does not fit by itself: a confirmed de novo that shares its
  // gene with an unphased rare het is still a confirmed de novo.
  const pair = !row.comp_het_group ? null : TRANS.includes(row.comp_het_status)
    ? { status: "met", text: "One of two variants in this gene on opposite copies (compound heterozygous)." }
    : { status: "partial", text: "One of two variants in this gene, but whether they are on opposite copies is not established." };
  if (pair?.status === "met") return pair;
  const own = ownInheritance(row, samples, parent, inheritedFrom);
  return pair && own.status !== "met" ? pair : own;
}

function ownInheritance(row, samples, parent, inheritedFrom) {
  switch (row.inheritance) {
    case "de_novo": return { status: "met", text: "Confirmed de novo: both parents are called reference here." };
    case "hom_recessive": return { status: "met", text: "Both copies carry it, one from each carrier parent." };
    case "x_linked": return { status: "met", text: "Hemizygous on X, from a carrier mother." };
    case "de_novo_unconfirmed":
      return { status: "partial", text: "Absent from both parents' calls, but a parent had no call here, so de novo is not confirmed." };
    case "de_novo_low_support":
      return { status: "partial", text: "Both parents are called reference here, but the reads do not pass the de novo test (a parent shows alt reads, the child's allele balance is off, or a genotype has too few reads or low quality), so de novo is not confirmed. Check the reads." };
    case "maternal": return inheritedFrom("mother", parent("mother"));
    case "paternal": return inheritedFrom("father", parent("father"));
    case "inherited":
    case "inherited_from_tested_parent":
      return { status: "partial", text: "Inherited from a parent; which parent, and whether they are affected, decides whether it fits." };
    default:
      return { status: "unknown", text: samples.length > 1 ? "Inheritance was not derived for this variant." : "No parents in this run, so inheritance can't be checked." };
  }
}

// 5. Could anything else explain it?
function alternatives(row, leading) {
  if (!leading) return { status: "unknown", text: "Checking the run's other strong candidates…" };
  const gene = row.annotation?.gene_symbol;
  const others = (leading.candidates || []).filter((candidate) => candidate.allele_id !== row.allele_id
    && !(row.comp_het_group && candidate.comp_het_group === row.comp_het_group)
    && !(gene && candidate.gene === gene));
  const listedCount = (leading.candidates || []).length;
  const unlisted = Math.max((leading.total || 0) - listedCount, 0);
  if (!others.length && !unlisted) {
    return { status: "met", text: `No other variant in this run is suggested or reviewed pathogenic, or ranked in Exomiser's top ${leading.exomiser_top || 10}.` };
  }
  const named = others.slice(0, 4).map((candidate) => {
    const why = candidate.reviewed ? `reviewed ${label(candidate.reviewed)}`
      : candidate.exomiser_rank && candidate.exomiser_rank <= (leading.exomiser_top || 10)
        ? `Exomiser rank ${candidate.exomiser_rank}` : label(candidate.suggested);
    return `${candidate.gene || "a variant"} (${why})`;
  });
  const count = others.length + unlisted;
  const more = count > named.length ? `, and ${count - named.length} more` : "";
  return { status: "partial",
           text: `${count} other strong candidate${count === 1 ? "" : "s"}: ${named.join(", ")}${more}. About one solved case in twenty has two diagnoses, so rule these in or out.` };
}

export const POINTS = [
  { key: "call", title: "The call is real" },
  { key: "classification", title: "The variant is pathogenic" },
  { key: "gene", title: "The gene is known to cause disease" },
  { key: "phenotype", title: "The disease matches the patient specifically" },
  { key: "family", title: "It fits the family" },
  { key: "alternatives", title: "Nothing else explains it" },
];

export function causeSummary(row, run, leading) {
  const annotation = row?.annotation || {};
  const answers = {
    call: callPoint(annotation),
    classification: classification(row, annotation),
    gene: geneDisease(row, annotation),
    phenotype: phenotype(row, annotation),
    family: family(row, run),
    alternatives: alternatives(row, leading),
  };
  return POINTS.map((point) => ({ ...point, ...answers[point.key] }));
}
