// The family check, as the relatedness stage recorded it (RelatednessRunAnnotator,
// under the run's tool_versions._relatedness; FamilyCheck judges the pairs).

export function familyCheckOf(run) {
  const receipt = run?.tool_versions?._relatedness;
  if (!receipt || receipt.status !== "complete" || !receipt.family) return null;
  return { ...receipt.family, tool: receipt.tool || "somalier" };
}

// The first sentence saying a declared parent is not the proband's, or null.
export function parentProblem(run) {
  const check = familyCheckOf(run);
  if (!check) return null;
  const parent = (check.relationships || []).find((r) => r.verdict === "problem" && [ "mother", "father" ].includes(r.role));
  return parent ? parent.why : null;
}
