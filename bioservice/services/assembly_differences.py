"""Candidate assembly differences from the order, strand and overlap of the alignments.

A transparent first pass over minimap2's primary alignments, for any upload,
fragmented or not; not SyRI. Each upload sequence is placed on its home
reference chromosome, the one holding most of its aligned bases, and its
alignments there are chained into a collinear backbone (a maximum-weight chain
in which the reference coordinate moves with the upload's). Then:

- inversion: an alignment on the home chromosome against its orientation;
- translocation: an alignment on another chromosome, or one on the home
  chromosome that is out of the backbone's order;
- duplication: reference sequence that two separate parts of the upload cover,
  each extra copy once and adjacent copies of one stretch as one row;
- insertion / deletion: at least 1 kb of net extra sequence on one side between
  consecutive backbone alignments, or a CIGAR insertion or deletion that long.

Only alignments with MAPQ >= 20 spanning >= 10 kb of reference count as
rearrangement evidence, which keeps repeats out. A misassembly, a collapsed
repeat or a second haplotype looks the same as a real difference, so every row
is a candidate to check on the dot plot, never a call. Coordinates are 0-based
half-open on both genomes; an insertion is a point on the reference and a
deletion a point on the upload.
"""
from bisect import bisect_left
from collections import Counter, defaultdict

DIFFERENCE_POLICY = {
    "method": "alignment-order-v2",
    "min_mapq": 20,
    "min_block_length": 10_000,
    "min_indel_length": 1_000,
    "min_duplication_overlap": 10_000,
    # Consecutive alignments of one moved or inverted segment, split by
    # divergence or small indels, are one event when they lie this close on
    # both genomes.
    "merge_gap": 20_000,
    "largest_in_report": 100,
}
TYPES = ("inversion", "translocation", "duplication", "insertion", "deletion")


class _Block:
    __slots__ = ("index", "q", "q0", "q1", "t", "t0", "t1", "strand")

    def __init__(self, index, record):
        self.index = index
        self.q, self.q0, self.q1 = record.query_name, record.query_start - 1, record.query_end
        self.t, self.t0, self.t1 = record.target_name, record.target_start - 1, record.target_end
        self.strand = record.strand

    @property
    def length(self):
        return self.t1 - self.t0


def _row(kind, block=None, *, reference=None, upload=None, size=None, evidence, note=""):
    reference = reference or (block.t, block.t0, block.t1)
    upload = upload or (block.q, block.q0, block.q1)
    return {"type": kind,
            "reference": {"sequence": reference[0], "start": reference[1], "end": reference[2]},
            "upload": {"sequence": upload[0], "start": upload[1], "end": upload[2]},
            "size": size if size is not None else reference[2] - reference[1],
            "orientation": block.strand if block else "+", "evidence": evidence, "note": note}


def _backbone(blocks, forward):
    """The maximum-weight chain of ``blocks`` (in upload order) whose reference
    starts increase (``forward``) or decrease, weighted by reference span.
    A Fenwick tree over the starts' ranks keeps it O(n log n)."""
    ordered = sorted(blocks, key=lambda b: (b.q0, b.q1))
    keys = sorted({b.t0 if forward else -b.t1 for b in ordered})
    rank = {key: i + 1 for i, key in enumerate(keys)}
    tree = [(0, -1)] * (len(keys) + 1)
    best, parent = [0] * len(ordered), [-1] * len(ordered)
    for i, block in enumerate(ordered):
        r = rank[block.t0 if forward else -block.t1] - 1
        value, j = 0, -1
        while r > 0:
            if tree[r][0] > value:
                value, j = tree[r]
            r -= r & -r
        best[i], parent[i] = value + block.length, j
        r = rank[block.t0 if forward else -block.t1]
        while r < len(tree):
            if best[i] > tree[r][0]:
                tree[r] = (best[i], i)
            r += r & -r
    if not ordered:
        return []
    i = max(range(len(ordered)), key=best.__getitem__)
    chain = []
    while i != -1:
        chain.append(ordered[i])
        i = parent[i]
    return chain[::-1]


def _project(block, t0, t1):
    """A reference stretch inside ``block`` as an upload stretch, interpolated
    linearly along the alignment."""
    span = block.t1 - block.t0
    a, b = (t0 - block.t0) / span, (t1 - block.t0) / span
    width = block.q1 - block.q0
    if block.strand == "-":
        a, b = 1 - b, 1 - a
    return block.q, block.q0 + round(a * width), block.q0 + round(b * width)


def _duplications(blocks, policy):
    """Reference stretches that separate parts of the upload both cover.

    The longest alignment over a stretch stands for the original; a shorter one
    from another part of the upload covering at least
    ``min_duplication_overlap`` of the longer ones is an extra copy, reported
    once. Reporting each overlapping pair instead grew with the square of the
    copies: 214,443 rows for the centromeric satellite of CHM13 chromosome 16,
    which GRCh38 only models. Extra copies next to each other on the upload
    that repeat the same reference stretch are one row, with their count.
    """
    minimum, gap = policy["min_duplication_overlap"], policy["merge_gap"]
    by_target = defaultdict(list)
    for block in blocks:
        by_target[block.t].append(block)
    copies = []  # (block, reference start, reference end, covered bases, whether the cover is on block.q)
    for group in by_target.values():
        # Longest first, so each block meets every longer block it may repeat.
        starts, placed, longest = [], [], 0
        for block in sorted(group, key=lambda b: (-b.length, b.index)):
            longest = longest or block.length
            first, last = bisect_left(starts, block.t0 - longest), bisect_left(starts, block.t1)
            covers = sorted((max(o.t0, block.t0), min(o.t1, block.t1), o.q == block.q) for o in placed[first:last]
                            if o.t1 > block.t0 and not (o.q == block.q and min(o.q1, block.q1) > max(o.q0, block.q0)))
            covered, end = 0, block.t0
            for lo, hi, _same in covers:
                covered += max(0, hi - max(lo, end))
                end = max(end, hi)
            if covered >= minimum:
                copies.append((block, covers[0][0], max(hi for _, hi, _ in covers), covered,
                               any(same for _, _, same in covers)))
            at = bisect_left(starts, block.t0)
            starts.insert(at, block.t0)
            placed.insert(at, block)
    runs = []
    for copy in sorted(copies, key=lambda c: (c[0].q, c[0].q0, c[0].q1)):
        block, t0, t1 = copy[:3]
        if runs:
            last = runs[-1]
            lb, lt0, lt1 = last[-1][0], min(c[1] for c in last), max(c[2] for c in last)
            if (block.q, block.t) == (lb.q, lb.t) and block.q0 - max(c[0].q1 for c in last) <= gap \
                    and t0 - lt1 <= gap and lt0 - t1 <= gap:
                last.append(copy)
                continue
        runs.append([copy])
    rows, duplicated = [], set()
    for run in runs:
        duplicated.update(copy[0].index for copy in run)
        uploads = [_project(block, t0, t1) for block, t0, t1, _covered, _same in run]
        first = run[0][0]
        if len(run) > 1:
            note = (f"{len(run)} adjacent copies of this reference stretch in the upload: a tandem or satellite "
                    "array the reference holds fewer copies of, a repeat collapsed in the reference, or a misassembly")
        elif run[0][4]:
            note = "repeated within one upload sequence"
        else:
            note = "two upload sequences cover this reference stretch: alternative haplotypes or redundant contigs?"
        rows.append(_row("duplication", first,
                         reference=(first.t, min(c[1] for c in run), max(c[2] for c in run)),
                         upload=(first.q, min(u[1] for u in uploads), max(u[2] for u in uploads)),
                         size=sum(c[3] for c in run), evidence="overlapping alignments", note=note))
        rows[-1]["alignments"] = len(run)
    return rows, duplicated


def _events(pending, gap):
    """Group (kind, block, evidence, note) entries, in upload order, into runs
    of one kind on one chromosome and strand that follow on with at most
    ``gap`` bp between them on both genomes."""
    runs = []
    for entry in sorted(pending, key=lambda e: (e[1].q0, e[1].q1)):
        kind, block, evidence, _note = entry
        if runs:
            last_kind, last, last_evidence, _ = runs[-1][-1]
            follows = block.t0 >= last.t0 if block.strand == "+" else block.t1 <= last.t1
            reference_gap = block.t0 - last.t1 if block.strand == "+" else last.t0 - block.t1
            if (kind, block.t, block.strand, evidence) == (last_kind, last.t, last.strand, last_evidence) \
                    and follows and block.q0 - last.q1 <= gap and abs(reference_gap) <= gap:
                runs[-1].append(entry)
                continue
        runs.append([entry])
    return runs


def find_differences(records, large_indels=(), *, policy=DIFFERENCE_POLICY, check_deadline=lambda: None):
    """Candidate differences from parsed PAF ``records`` and the CIGAR indels of
    at least ``min_indel_length`` that ``alignment_metrics`` collected."""
    blocks = [_Block(i, r) for i, r in enumerate(records)
              if r.mapq >= policy["min_mapq"] and r.target_end - r.target_start + 1 >= policy["min_block_length"]]
    rows, duplicated = _duplications(blocks, policy)
    by_query = defaultdict(list)
    for block in blocks:
        by_query[block.q].append(block)
    for query, group in by_query.items():
        check_deadline()
        bases = Counter()
        for block in group:
            bases[block.t] += block.length
        home = max(bases, key=lambda t: (bases[t], t))
        on_home = [b for b in group if b.t == home]
        strands = Counter()
        for block in on_home:
            strands[block.strand] += block.length
        orientation = "+" if strands["+"] >= strands["-"] else "-"
        backbone = _backbone([b for b in on_home if b.strand == orientation], orientation == "+")
        on_backbone = {b.index for b in backbone}
        ends = (min(b.q0 for b in group), max(b.q1 for b in group))
        pending = []
        for block in group:
            if block.index in on_backbone or block.index in duplicated:
                continue
            if block.t != home:
                pending.append(("translocation", block, "alignment chromosome", None))
            elif block.strand != orientation:
                pending.append(("inversion", block, "alignment strand", ""))
            else:
                pending.append(("translocation", block, "alignment order", f"out of order within {home}"))
        for run in _events(pending, policy["merge_gap"]):
            kind, first, evidence, note = run[0]
            blocks = [entry[1] for entry in run]
            reference = (first.t, min(b.t0 for b in blocks), max(b.t1 for b in blocks))
            upload = (query, min(b.q0 for b in blocks), max(b.q1 for b in blocks))
            if note is None:
                where = "an end" if upload[1] == ends[0] or upload[2] == ends[1] else "the middle"
                note = f"at {where} of {query}, which otherwise aligns to {home}"
            rows.append(_row(kind, first, reference=reference, upload=upload, evidence=evidence, note=note))
            rows[-1]["alignments"] = len(blocks)
        others = [b for b in group if b.index not in on_backbone]
        for before, after in zip(backbone, backbone[1:]):
            upload_gap = after.q0 - before.q1
            if orientation == "+":
                reference_gap, site = after.t0 - before.t1, before.t1
            else:
                reference_gap, site = before.t0 - after.t1, after.t1
            # Alignments inside the gap already explain their share of it: an
            # inversion in place covers both sides, a foreign insertion only
            # the upload's, so neither is counted again as an indel.
            inside = [b for b in others if b.q0 >= before.q1 and b.q1 <= after.q0]
            upload_gap -= sum(b.q1 - b.q0 for b in inside)
            reference_gap -= sum(b.length for b in inside if b.t == home
                                 and site <= b.t0 and b.t1 <= site + max(reference_gap, 0))
            net = upload_gap - reference_gap
            if net >= policy["min_indel_length"]:
                rows.append(_row("insertion", before, reference=(home, site, site),
                                 upload=(query, before.q1, before.q1 + net), size=net,
                                 evidence="gap between collinear alignments"))
            elif -net >= policy["min_indel_length"]:
                rows.append(_row("deletion", before, reference=(home, site, site - net),
                                 upload=(query, before.q1, before.q1), size=-net,
                                 evidence="gap between collinear alignments"))
    for record, op, t0, t1, q0, q1 in large_indels:
        if record.mapq < policy["min_mapq"]:
            continue
        lo, hi = min(q0, q1), max(q0, q1)
        if op == "I":
            rows.append(_row("insertion", reference=(record.target_name, t0, t0), upload=(record.query_name, lo, hi),
                             size=hi - lo, evidence="CIGAR"))
        else:
            rows.append(_row("deletion", reference=(record.target_name, t0, t1), upload=(record.query_name, lo, lo),
                             size=t1 - t0, evidence="CIGAR"))
        rows[-1]["orientation"] = record.strand
    rows.sort(key=lambda row: (row["reference"]["sequence"], row["reference"]["start"], row["type"]))
    return rows


def difference_summary(rows, policy=DIFFERENCE_POLICY):
    """The report's section: counts and bases per type, and the largest rows."""
    counts, bases = Counter(), Counter()
    for row in rows:
        counts[row["type"]] += 1
        bases[row["type"]] += row["size"]
    largest = sorted(rows, key=lambda row: (-row["size"], row["type"]))[:policy["largest_in_report"]]
    return {"policy": policy, "coordinate_system": "0-based-half-open",
            "counts": {kind: counts[kind] for kind in TYPES},
            "bases": {kind: bases[kind] for kind in TYPES}, "largest": largest,
            "limitation": "Candidates from the alignments' order, strand and overlap. A misassembly, collapsed "
                          "repeat or second haplotype looks the same as a real rearrangement; check each on the dot plot."}


def write_bedpe(path, rows, check_deadline=lambda: None):
    """Every candidate as BEDPE: reference first, upload second, 0-based half-open."""
    tmp = path.with_suffix(".tmp")
    with tmp.open("w") as stream:
        stream.write("#chrom1\tstart1\tend1\tchrom2\tstart2\tend2\tname\tscore\tstrand1\tstrand2"
                     "\ttype\tsize\tevidence\tnote\n")
        for i, row in enumerate(rows, 1):
            check_deadline()
            ref, up = row["reference"], row["upload"]
            stream.write("\t".join(str(value) for value in (
                ref["sequence"], ref["start"], ref["end"], up["sequence"], up["start"], up["end"],
                f"{row['type']}_{i}", ".", "+", row["orientation"], row["type"], row["size"],
                row["evidence"], row["note"] or "."))
                + "\n")
    tmp.replace(path)
