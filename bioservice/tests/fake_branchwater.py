"""A stand-in for branchwater's ``sourmash scripts fastgather`` and
``manysearch``. fastgather is a small but honest gather (greedy, by shared
k-mers) over a one-genome test database; manysearch scores the query against
every signature in a pathlist with sourmash itself. Both write the CSV columns
and log lines the real plugin writes, and can sleep or fail, so the
contamination screen and reference matching are tested without the plugin or
the GTDB download. manysearch leaves out unreadable or incompatible references
with a warning and exits 0, as the plugin does; FAKE_MANYSEARCH_DROP leaves one
out silently and FAKE_MANYSEARCH_BAD_MD5 garbles a match.
"""
import csv
import random
import stat
import sys

import sourmash
from sourmash.save_load import SaveSignaturesToLocation

CONTAMINANT_NAME = "GCF_900000001.1 Testella contaminans strain T1"
LINEAGE = ["GCF_900000001.1", "d__Bacteria", "p__Testota", "c__Testia", "o__Testales", "f__Testaceae",
           "g__Testella", "s__Testella contaminans"]

FAKE = f"""#!{sys.executable}
import csv, os, sys, time
import sourmash
args = sys.argv[1:]
if args[:2] not in (["scripts", "fastgather"], ["scripts", "manysearch"]):
    print("unsupported:", args); sys.exit(2)
query, database = args[2], args[3]
options = dict(zip(args[4::2], args[5::2]))
print("== This is sourmash version 4.9.4. ==")
print("=> sourmash_plugin_branchwater 0.9.15; cite Irber et al., doi: 10.1101/2022.11.02.514947")
if args[1] == "manysearch":
    if os.environ.get("FAKE_MANYSEARCH_FAIL"):
        print("simulated failure"); sys.exit(2)
    ksize, scaled, moltype = int(options["-k"]), int(options["-s"]), options.get("-m", "DNA")
    # A query that is a list of paths holds many queries, as the plugin allows.
    queries = [line.strip() for line in open(query) if line.strip()] if query.endswith(".txt") else [query]
    uploads = [s for path in queries for s in sourmash.load_file_as_signatures(path, ksize=ksize, select_moltype=moltype)]
    print(f"Loaded {{len(uploads)}} query signature(s)")
    paths = [line.strip() for line in open(database) if line.strip()]
    if os.environ.get("FAKE_MANYSEARCH_DROP"):
        paths = paths[:-1]
    loaded, skipped, rows, database_signatures = 0, 0, [], []
    for path in paths:
        try:
            found = list(sourmash.load_file_as_signatures(path))
        except Exception:
            print(f"WARNING: could not load sketches from path '{{path}}'"); continue
        found = [s for s in found if s.minhash.ksize == ksize and s.minhash.moltype == moltype
                 and s.minhash.scaled <= scaled]
        if not found:
            skipped += 1; continue
        loaded += len(found)
        database_signatures += found
    for upload in uploads:
        for signature in database_signatures:
            against = signature.minhash.downsample(scaled=scaled)
            shared = upload.minhash.count_common(against)
            if not shared:
                continue
            ani = upload.minhash.max_containment_ani(against).ani if moltype == "DNA" else None
            rows.append({{"query_name": upload.name, "query_md5": upload.md5sum(), "match_name": signature.name,
                          "containment": shared / len(upload.minhash), "intersect_hashes": shared,
                          "ksize": ksize, "scaled": scaled, "moltype": moltype,
                          "match_md5": "0" * 32 if os.environ.get("FAKE_MANYSEARCH_BAD_MD5") else signature.md5sum(),
                          "jaccard": upload.minhash.jaccard(against),
                          "max_containment": shared / min(len(upload.minhash), len(against)),
                          "query_containment_ani": "", "match_containment_ani": "", "average_containment_ani": "",
                          "max_containment_ani": "" if ani is None else ani,
                          "containment_target_in_query": shared / len(against)}})
    if skipped:
        print(f"WARNING: skipped {{skipped}} search paths - no compatible signatures.")
    print(f"Loaded {{loaded}} search signature(s)")
    with open(options["-o"], "w", newline="") as handle:
        if rows:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    sys.exit(0)
time.sleep(float(os.environ.get("FAKE_FASTGATHER_SLEEP", "0")))
if os.environ.get("FAKE_FASTGATHER_FAIL"):
    print("simulated failure"); sys.exit(2)
scaled, threshold = int(options["-s"]), int(options["-t"])
upload = next(iter(sourmash.load_file_as_signatures(query, ksize=31))).minhash.downsample(scaled=scaled)
against = list(sourmash.load_file_as_signatures(database, ksize=31))
print(f"Loaded {{len(against)}} search signature(s)")
remaining, rows = set(upload.hashes), []
for signature in against:
    shared = remaining & set(signature.minhash.downsample(scaled=scaled).hashes)
    if len(shared) * scaled >= threshold:
        rows.append({{"intersect_bp": len(shared) * scaled, "f_unique_to_query": len(shared) / len(upload.hashes),
                      "match_name": signature.name, "match_md5": signature.md5sum(),
                      "unique_intersect_bp": len(shared) * scaled, "gather_result_rank": len(rows),
                      "query_bp": len(upload.hashes) * scaled, "match_containment_ani": 0.99}})
        remaining -= shared
if rows:
    with open(options["-o"], "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
"""


def random_sequence(length, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def sketch(sequence, name):
    minhash = sourmash.MinHash(n=0, ksize=31, scaled=1000)
    minhash.add_sequence(sequence, force=True)
    return sourmash.SourmashSignature(minhash, name=name)


def write_signature(path, records):
    """The upload's sketch, as the matching stage leaves it beside the FASTA."""
    with SaveSignaturesToLocation(str(path)) as save:
        save.add(sketch("".join(records.values()), "upload"))


def install(directory, contaminant):
    """Write the stand-in, a database holding ``contaminant``'s sketch and its
    lineage CSV under ``directory``; returns (binary, database, taxonomy)."""
    directory.mkdir(parents=True, exist_ok=True)
    binary = directory / "sourmash"
    binary.write_text(FAKE)
    binary.chmod(binary.stat().st_mode | stat.S_IEXEC)
    database = directory / "gtdb-test.zip"
    with SaveSignaturesToLocation(str(database)) as save:
        save.add(sketch(contaminant, CONTAMINANT_NAME))
    taxonomy = directory / "lineages.csv"
    with taxonomy.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["ident", "superkingdom", "phylum", "class", "order", "family", "genus", "species"])
        writer.writerow(LINEAGE)
    return binary, database, taxonomy
