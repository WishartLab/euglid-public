// The "Is this the cause?" points for a report's findings, computed by the same
// code the evidence panel runs (app/javascript/lib/variant/causeSummary.js), so a
// report and the panel cannot disagree. CauseSummaryRunner calls this with
// {"rows", "run", "leading"} on stdin; it writes {allele_id: points} on stdout.
import { causeSummary } from "../../app/javascript/lib/variant/causeSummary.js";

const chunks = [];
for await (const chunk of process.stdin) chunks.push(chunk);
const { rows = [], run = {}, leading = null } = JSON.parse(Buffer.concat(chunks).toString("utf8") || "{}");

const out = {};
for (const row of rows) out[row.allele_id] = causeSummary(row, run, leading);
process.stdout.write(JSON.stringify(out));
