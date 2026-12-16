// The call-confidence verdict as the page shows it (CallConfidence in Rails;
// docs/VARIANT_PIPELINE.md, "Call confidence"): solid, check reads, likely
// artifact, each with the reasons the stage wrote.

export const VERDICT = {
  solid: { label: "Solid call", style: "bg-green-50 text-green-800 ring-green-300" },
  check_reads: { label: "Check reads", style: "bg-amber-50 text-amber-800 ring-amber-300" },
  likely_artifact: { label: "Likely artifact", style: "bg-red-50 text-red-800 ring-red-300" },
};

export const GROUP_LABEL = { reads: "Reads", site: "Site", recurrence: "Recurrence" };

const ROLE_ORDER = { proband: 0, mother: 1, father: 2 };

export function callConfidence(annotation) {
  const value = annotation?.call_confidence;
  return value && VERDICT[value.verdict] ? value : null;
}

// Proband, then mother, then father.
export function people(confidence) {
  return [ ...(confidence?.people || []) ]
    .sort((a, b) => (ROLE_ORDER[a.role] ?? 9) - (ROLE_ORDER[b.role] ?? 9));
}

export function percent(balance) {
  return balance == null ? "—" : `${Math.round(balance * 100)}%`;
}

// "Is this the cause?" opens on it: the other points assume the call is real.
export function callPoint(annotation) {
  const confidence = callConfidence(annotation);
  if (!confidence) return { status: "unknown", text: "The call was not judged from its reads (a copy-number or structural call, chrM, or a run judged before this check)." };
  const reasons = (confidence.flags || []).map((flag) => flag.text).join(" ");
  if (confidence.verdict === "solid") {
    return { status: "met", text: "The reads and site metrics support the call." };
  }
  if (confidence.verdict === "check_reads") {
    return { status: "partial", text: `Check the reads: ${reasons}` };
  }
  return { status: "against", text: `Likely an artifact: ${reasons}` };
}
