"""Which structures show a variant's residue, in tier order.

1. **Experimental (PDB).** PDBe's entries for the UniProt entry, keeping those
   whose best chain *observed* the residue, ranked by method and resolution.
   The best is downloaded and checked: the residue must be modelled with the
   reference amino acid and no engineered mutation within 8 Å. Up to
   PDB_TRIES candidates are tried.
2. **Predicted (AlphaFold DB).** The model of exactly our protein (its
   sequenceChecksum equals our sequence's MD5), looked up under the stored
   UniProt isoform first, then the entry. Failing an exact model, one whose
   sequence places the residue with an identical ±10-residue window.

When both tiers place the residue, the predicted model is superposed onto the
experimental chain, so the view shows where the prediction agrees with what
was solved.

**Whole protein** (no `position`; a gene card). The same two tiers, accepted on
the whole sequence instead of one residue (structure_residues.sequence_agreement):
the PDB chain that observes most of the protein, ranked from PDBe's observed
ranges before anything is downloaded, with its departures from the natural
sequence counted; the AlphaFold DB model of exactly the protein or of a close
isoform. The superposition is over the whole chain, and `pdb_candidates` lists
the best few entries with the part of the protein each shows.

Every structure in the answer names its tier, source, ID and version, licence,
the cached file (relative to the structures root, for Rails to serve), and the
residue in that file's own numbering. A source that could not be reached is
listed in `unavailable`; when nothing could be reached at all the caller gets
StructureSourceError rather than an empty answer.
"""
from __future__ import annotations

import hashlib
import logging
import math

from services import structure_cache
from services.structure_residues import (
    MIN_COVERAGE, MIN_IDENTITY, by_sequence_position, by_uniprot_number, check_residue, clean_sequence,
    differences, map_positions, nearby_differences, one_letter, read_chain, sequence_agreement,
)
from services.structure_superpose import SuperpositionError, superpose
from tools import structure_sources
from tools.structure_sources import StructureSourceError

logger = logging.getLogger(__name__)

PDB_TRIES = 3
# Whole-protein answers list the next best PDB entries for the reader to open.
CANDIDATES_SHOWN = 5
# Coverage within one band counts as equal when ranking whole-protein entries.
COVERAGE_BAND = 0.05
# "Good" experimental resolution, as the research recommendation set it: a
# judgement, not a standard. Worse entries are still used, ranked after these.
GOOD_RESOLUTION = {"X-ray diffraction": 3.0, "Electron Microscopy": 3.5}


def resolve(*, uniprot_accession: str, sequence: str, position: int | None = None, ref_aa: str | None = None,
            uniprot_isoform: str | None = None, sources=structure_sources, cache=structure_cache) -> dict:
    ours = clean_sequence(sequence)
    answer = {
        "uniprot_accession": uniprot_accession,
        "uniprot_isoform": uniprot_isoform,
        "position": position,
        "sequence_md5": hashlib.md5(ours.encode()).hexdigest(),
        "structures": [],
        "superposition": None,
        "unavailable": [],
        "notes": [],
        "pdb_candidates": [],
    }
    whole = position is None
    expected = one_letter(ref_aa)
    if not whole and expected and (position > len(ours) or ours[position - 1] != expected):
        raise ValueError(f"our protein does not have {ref_aa} at residue {position}; "
                         "the variant and the stored protein disagree")

    experimental = predicted = None
    try:
        experimental = (_experimental_whole(uniprot_accession, ours, sources, cache, answer) if whole
                        else _experimental(uniprot_accession, ours, position, sources, cache, answer["notes"]))
    except StructureSourceError as exc:
        logger.warning("PDB tier failed for %s: %s", uniprot_accession, exc)
        answer["unavailable"].append({"source": "pdb", "error": str(exc)})
    try:
        predicted = (_predicted_whole(uniprot_accession, uniprot_isoform, ours, sources, cache, answer["notes"])
                     if whole else _predicted(uniprot_accession, uniprot_isoform, ours, position, sources, cache,
                                              answer["notes"]))
    except StructureSourceError as exc:
        logger.warning("AlphaFold DB tier failed for %s: %s", uniprot_accession, exc)
        answer["unavailable"].append({"source": "afdb", "error": str(exc)})

    if len(answer["unavailable"]) == 2:
        raise StructureSourceError("; ".join(u["error"] for u in answer["unavailable"]))

    for found in (experimental, predicted):
        if found:
            answer["structures"].append(found["public"])

    if experimental and predicted:
        try:
            result = superpose(experimental["residues"], predicted["residues"], center=position,
                               moving_predicted=True)
            answer["superposition"] = {"fixed": experimental["public"]["id"],
                                       "moving": predicted["public"]["id"], **result}
        except SuperpositionError as exc:
            answer["notes"].append(f"Not superposed: {exc}.")
    return answer


# --- tier 1 -------------------------------------------------------------------

def _resolution(extra):
    """PDBe's resolution in Å, or None. NMR entries come with 0.0, which would
    otherwise rank as the sharpest structure of all and print as "0.0 Å"."""
    value = extra.get("resolution")
    return value if isinstance(value, (int, float)) and value > 0 else None


def _experimental(accession, ours, position, sources, cache, notes):
    entries = cache.cached_lookup("pdbe", accession, lambda: sources.pdbe_entries(accession))
    if not entries or not entries.get("data"):
        notes.append("No experimental structure of this protein is in the PDB.")
        return None

    canonical = clean_sequence(entries.get("sequence", ""))
    mapping = map_positions(ours, canonical)
    check = check_residue(ours, canonical, position, mapping=mapping)
    if not check.placed:
        notes.append(f"PDB numbers this protein on its UniProt canonical sequence, where the variant's "
                     f"residue cannot be placed ({check.reason}).")
        return None
    target = check.position

    candidates = [e for e in entries["data"] if _observes(e, target)]
    if not candidates:
        notes.append(f"{len(entries['data'])} PDB entries hold this protein; none resolves residue "
                     f"{target} (UniProt numbering).")
        return None
    candidates.sort(key=_rank)

    for entry in candidates[:PDB_TRIES]:
        pdb_id, chain = entry["accession"].lower(), entry["bestChainId"]
        cached = cache.cached_file("pdb", pdb_id, "entry.cif",
                                   sources.PDBE_ENTRY_CIF.format(pdb_id=pdb_id), gunzip=True,
                                   refresh_days=cache.REFRESH_DAYS)
        by_number = by_uniprot_number(read_chain(cached.path, chain), accession)
        residue = by_number.get(target)
        if residue is None or residue.aa != canonical[target - 1]:
            notes.append(f"PDB {pdb_id} chain {chain} does not model residue {target} as expected.")
            continue
        engineered = nearby_differences(by_number, canonical, target)
        if engineered:
            notes.append(f"PDB {pdb_id} chain {chain} differs from the natural sequence within 8 Å of the "
                         f"residue (UniProt {', '.join(map(str, engineered))}); not used.")
            continue
        extra = entry.get("additionalData", {})
        # Keyed by our positions, through the canonical mapping, for superposition.
        inverse = {theirs: mine for mine, theirs in mapping.items()}
        return {
            "residues": {inverse[n]: r for n, r in by_number.items() if n in inverse},
            "public": {
                "tier": "experimental", "source": "pdb", "id": pdb_id.upper(), "chain": chain,
                "version": None, "method": extra.get("experiment"), "resolution": _resolution(extra),
                "title": extra.get("title"), "licence": structure_cache.LICENCES["pdb"],
                "file": cached.relative, "sha256": cached.sha256, "fetched_at": cached.fetched_at,
                "residue": {"check": check.status, "uniprot_position": target, "chain": chain,
                            "label_seq_id": residue.label_seq_id, "auth_seq_id": residue.auth_seq_id,
                            "ins_code": residue.ins_code, "amino_acid": residue.aa},
                "candidates": len(candidates),
            },
        }
    return None


def _observes(entry, uniprot_position):
    return any(r.get("indexType") == "UNIPROT" and r.get("observed") == "Y"
               and r["startIndex"] <= uniprot_position <= r["endIndex"] for r in entry.get("residues", []))


def _rank(entry):
    extra = entry.get("additionalData", {})
    method, resolution = extra.get("experiment"), _resolution(extra)
    good = method in GOOD_RESOLUTION and resolution is not None and resolution <= GOOD_RESOLUTION[method]
    return (0 if good else 1, resolution if resolution is not None else math.inf,
            -(extra.get("residueCount") or 0), entry["accession"])


def _experimental_whole(accession, ours, sources, cache, answer):
    """The PDB chain that shows most of our protein. Entries are ranked from
    PDBe's observed ranges (no download): good resolution first, then the share
    of our protein observed (in COVERAGE_BAND steps), then resolution. Only the chosen chain is fetched;
    its departures from the natural sequence are counted, not refused, since
    no single residue is in question."""
    notes = answer["notes"]
    entries = cache.cached_lookup("pdbe", accession, lambda: sources.pdbe_entries(accession))
    if not entries or not entries.get("data"):
        notes.append("No experimental structure of this protein is in the PDB.")
        return None

    canonical = clean_sequence(entries.get("sequence", ""))
    mapping = map_positions(ours, canonical)
    agreement = sequence_agreement(ours, canonical, mapping)
    if not agreement.same_protein:
        notes.append("PDB numbers this protein on its UniProt canonical sequence, which differs from the "
                     f"stored protein ({_agreement_text(agreement)}).")
        return None
    inverse = {theirs: mine for mine, theirs in mapping.items()}

    scored = [(e, observed) for e in entries["data"] if (observed := _observed_ours(e, inverse))]
    if not scored:
        notes.append(f"{len(entries['data'])} PDB entries hold this protein; none observed any of its "
                     "residues.")
        return None
    scored.sort(key=lambda pair: _rank_whole(pair[0], len(pair[1]), len(ours)))
    answer["pdb_candidates"] = [_candidate(e, observed, len(ours)) for e, observed in scored[:CANDIDATES_SHOWN]]

    for entry, _observed in scored[:PDB_TRIES]:
        pdb_id, chain = entry["accession"].lower(), entry["bestChainId"]
        cached = cache.cached_file("pdb", pdb_id, "entry.cif",
                                   sources.PDBE_ENTRY_CIF.format(pdb_id=pdb_id), gunzip=True,
                                   refresh_days=cache.REFRESH_DAYS)
        by_number = by_uniprot_number(read_chain(cached.path, chain), accession)
        residues = {inverse[n]: r for n, r in by_number.items() if n in inverse}
        if not residues:
            notes.append(f"PDB {pdb_id} chain {chain} has no residues numbered on {accession}.")
            continue
        extra = entry.get("additionalData", {})
        return {
            "residues": residues,
            "public": {
                "tier": "experimental", "source": "pdb", "id": pdb_id.upper(), "chain": chain,
                "version": None, "method": extra.get("experiment"), "resolution": _resolution(extra),
                "title": extra.get("title"), "licence": structure_cache.LICENCES["pdb"],
                "file": cached.relative, "sha256": cached.sha256, "fetched_at": cached.fetched_at,
                "residue": None, "candidates": len(scored),
                "agreement": agreement.as_json(),
                "coverage": _coverage(residues, len(ours)),
                "engineered": len(differences(by_number, canonical)),
            },
        }
    return None


def _observed_ours(entry, inverse):
    """Our protein's positions that an entry's best chain observed."""
    observed = set()
    for r in entry.get("residues", []):
        if r.get("indexType") == "UNIPROT" and r.get("observed") == "Y":
            observed.update(inverse[n] for n in range(r["startIndex"], r["endIndex"] + 1) if n in inverse)
    return observed


def _rank_whole(entry, observed, length):
    """Good resolution first, then coverage in COVERAGE_BAND steps (93% and 91%
    of the protein are the same for a reader, so the sharper of the two wins),
    then resolution, then the exact count."""
    extra = entry.get("additionalData", {})
    method, resolution = extra.get("experiment"), _resolution(extra)
    good = method in GOOD_RESOLUTION and resolution is not None and resolution <= GOOD_RESOLUTION[method]
    band = math.floor(observed / length / COVERAGE_BAND)
    return (0 if good else 1, -band, resolution if resolution is not None else math.inf, -observed,
            entry["accession"])


def _coverage(positions, length):
    """Which part of our protein a structure shows, in our numbering."""
    return {"first": min(positions), "last": max(positions), "observed": len(positions),
            "fraction": round(len(positions) / length, 4)}


def _candidate(entry, observed, length):
    extra = entry.get("additionalData", {})
    return {"id": entry["accession"].upper(), "chain": entry["bestChainId"],
            "method": extra.get("experiment"), "resolution": _resolution(extra),
            "title": extra.get("title"), **_coverage(observed, length)}


# --- tier 2 -------------------------------------------------------------------

def _predicted(accession, isoform, ours, position, sources, cache, notes):
    md5 = hashlib.md5(ours.encode()).hexdigest()
    models = _alphafold_models(accession, isoform, md5, sources, cache)

    exact = [m for m in models if m.get("sequenceChecksum") == md5]
    chosen, check = None, None
    for model in exact or models:
        check = check_residue(ours, model.get("sequence", ""), position)
        if check.placed:
            chosen = model
            break
    if chosen is None:
        if models:
            notes.append(f"AlphaFold DB has {len(models)} model(s) for {accession}, none of exactly this "
                         f"protein that places residue {position}.")
        else:
            notes.append("AlphaFold DB has no model of this protein.")
        return None

    cif, pae = _alphafold_files(chosen, cache, notes)
    start = int(chosen.get("sequenceStart") or 1)
    by_position = by_sequence_position(read_chain(cif.path, "A"), start=start)
    residue = by_position.get(check.position)
    if residue is None:
        notes.append(f"{chosen['modelEntityId']} does not contain residue {check.position}.")
        return None
    mapping = map_positions(ours, clean_sequence(chosen.get("sequence", "")))
    inverse = {theirs: mine for mine, theirs in mapping.items()}
    plddt = residue.b_factor if not math.isnan(residue.b_factor) else None
    public = _predicted_public(chosen, md5, cif, pae)
    public["residue"] = {"check": check.status, "uniprot_position": check.position, "chain": "A",
                         "label_seq_id": residue.label_seq_id, "auth_seq_id": residue.auth_seq_id,
                         "ins_code": residue.ins_code, "amino_acid": residue.aa, "plddt": plddt,
                         "interpretable": plddt is not None and plddt >= 70}
    return {"residues": {inverse[n]: r for n, r in by_position.items() if n in inverse}, "public": public}


def _predicted_whole(accession, isoform, ours, sources, cache, notes):
    """The AlphaFold DB model of our whole protein: exactly its sequence, or else
    a related isoform's model that sequence_agreement accepts as the same protein."""
    md5 = hashlib.md5(ours.encode()).hexdigest()
    models = _alphafold_models(accession, isoform, md5, sources, cache)
    exact = [m for m in models if m.get("sequenceChecksum") == md5]

    best = None
    for model in exact or models:
        theirs = clean_sequence(model.get("sequence", ""))
        mapping = map_positions(ours, theirs)
        agreement = sequence_agreement(ours, theirs, mapping)
        if model in exact or agreement.same_protein:
            score = (model in exact, agreement.identity * agreement.coverage)
            if best is None or score > best[0]:
                best = (score, model, mapping, agreement)
    if best is None:
        if models:
            closest = max((sequence_agreement(ours, m.get("sequence", "")) for m in models),
                          key=lambda a: a.identity * a.coverage)
            notes.append(f"AlphaFold DB has {len(models)} model(s) for {accession}, none close enough to "
                         f"the stored protein to show ({_agreement_text(closest)}).")
        else:
            notes.append("AlphaFold DB has no model of this protein.")
        return None

    _, chosen, mapping, agreement = best
    cif, pae = _alphafold_files(chosen, cache, notes)
    start = int(chosen.get("sequenceStart") or 1)
    by_position = by_sequence_position(read_chain(cif.path, "A"), start=start)
    inverse = {theirs: mine for mine, theirs in mapping.items()}
    public = _predicted_public(chosen, md5, cif, pae)
    public["residue"] = None
    public["agreement"] = agreement.as_json()
    return {"residues": {inverse[n]: r for n, r in by_position.items() if n in inverse}, "public": public}


def _alphafold_models(accession, isoform, md5, sources, cache):
    """AlphaFold DB's models under the stored isoform, then the entry, stopping
    at the first key that has a model of exactly our sequence."""
    keys = [k for k in dict.fromkeys([isoform, accession]) if k]
    models = []
    for key in keys:
        found = cache.cached_lookup("afdb", key, lambda key=key: sources.alphafold_models(key))
        models.extend(m for m in found if m.get("modelEntityId") not in {x.get("modelEntityId") for x in models})
        if any(m.get("sequenceChecksum") == md5 for m in models):
            break
    return models


def _alphafold_files(model, cache, notes):
    model_id, version = model["modelEntityId"], str(model.get("latestVersion"))
    directory = f"{model_id}-v{version}"
    cif = cache.cached_file("afdb", directory, "model.cif", model["cifUrl"], version=version)
    pae = None
    if model.get("paeDocUrl"):
        try:
            pae = cache.cached_file("afdb", directory, "pae.json", model["paeDocUrl"], version=version)
        except StructureSourceError as exc:
            notes.append(f"The predicted aligned error for {model_id} could not be fetched: {exc}.")
    return cif, pae


def _predicted_public(model, md5, cif, pae):
    return {
        "tier": "predicted", "source": "afdb", "id": model["modelEntityId"], "chain": "A",
        "version": str(model.get("latestVersion")),
        "method": model.get("toolUsed"), "resolution": None,
        "global_plddt": model.get("globalMetricValue"),
        "exact_sequence": model.get("sequenceChecksum") == md5,
        "licence": structure_cache.LICENCES["afdb"],
        "file": cif.relative, "sha256": cif.sha256, "fetched_at": cif.fetched_at,
        "pae_file": pae.relative if pae else None,
    }


def _agreement_text(agreement):
    return (f"{agreement.identity:.0%} identical over {agreement.coverage:.0%} of it; "
            f"at least {MIN_IDENTITY:.0%} over {MIN_COVERAGE:.0%} is needed")
