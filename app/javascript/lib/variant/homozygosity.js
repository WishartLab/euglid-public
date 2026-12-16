// Runs of homozygosity and UPD regions, as the homozygosity stage recorded them
// (HomozygosityRunAnnotator, under the run's tool_versions._homozygosity).

const label = (chrom) => String(chrom || "").replace(/^chr/i, "").toUpperCase();

export function homozygosityOf(run) {
  const receipt = run?.tool_versions?._homozygosity;
  if (!receipt || receipt.status !== "complete") return null;
  return { roh: receipt.roh || null, upd: receipt.upd || null };
}

// The ROH and UPD regions holding a position, or null for each.
export function regionsAt(run, chrom, pos) {
  const found = homozygosityOf(run);
  if (!found || pos == null) return { roh: null, upd: null };
  const inside = (region) => label(region.chrom) === label(chrom) && pos >= region.start && pos <= region.end;
  return {
    roh: (found.roh?.regions || []).find(inside) || null,
    upd: (found.upd?.regions || []).find(inside) || null,
  };
}

export const megabases = (bases) => `${(bases / 1e6).toFixed(1)} Mb`;

// "maternal isodisomy" from upd's ORIGIN and TYPE ("isodisomy/deletion").
export function updLabel(region) {
  const type = String(region?.type || "").includes("iso") ? "isodisomy" : "heterodisomy";
  return [ region?.origin, type ].filter(Boolean).join(" ");
}
