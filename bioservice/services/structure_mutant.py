"""A missense variant's protein, modelled on its wild-type structure.

AlphaFold-type predictors do not capture what one substitution does (Buel &
Walters 2022; Pak et al. 2023), so the mutant is not predicted. It is built
where the wild type already is:

1. PDBFixer takes the template chain (a PDB chain or an AlphaFold DB model from
   the structure cache), drops ligands and water, substitutes the residue (for
   the mutant only), and completes missing heavy atoms and hydrogens.
2. OpenMM relaxes it with Amber14 and GBn2 implicit solvent. Side chains within
   8 Å of the residue are free, their backbone lightly held, everything beyond
   8 Å held firmly where the template put it.

The wild type goes through exactly the same steps, so what the comparison shows
is the substitution rather than the relaxation: the mutant is compared with the
*processed* wild type, never the raw file. Solvent matters here: on DEFB119
E43K, a charge reversal, a vacuum relaxation moved 11 neighbouring atoms by more
than 1 Å that the implicit-solvent one left in place (0 atoms, 0.23 Å).

Minimisation stops after 300 steps or at a 50 kJ/mol/nm gradient. Against a full
minimisation it changed no atom near the residue by as much as 1 Å on the cases
measured (CYP24A1 C303S, DEFB119 E43K) and takes about 40 s per structure on an
860-residue protein rather than 60–100 s.

What it reports, for the processed wild type against the mutant, in the same
frame (the restraints keep it): heavy-atom RMSD over the residues within 10 Å,
residues in contact with the variant residue (heavy atoms within 4 Å) gained and
lost, polar contacts (N/O within 3.5 Å) gained and lost, and the residue's
relative solvent accessibility in each.
"""
from __future__ import annotations

import json
import os
import shutil
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from services.structure_cache import structures_root
from variants.eukaryote_io import file_lock, safe_path, sha256

PROTOCOL = "wt-template-gbn2-v1"
FORCEFIELD = ("amber14-all.xml", "implicit/gbn2.xml")
MOBILE_RADIUS_NM = 0.8
OUTSIDE_K = 5000.0          # kJ/mol/nm², heavy atoms beyond 8 Å
NEAR_BACKBONE_K = 200.0     # backbone within 8 Å
TOLERANCE = 50.0            # kJ/mol/nm
MAX_ITERATIONS = 300
LOCAL_RADIUS = 10.0         # Å, for the local RMSD
CONTACT = 4.0               # Å, heavy-atom contact
POLAR = 3.5                 # Å, N/O to N/O
THREADS = os.getenv("STRUCTURE_MODEL_THREADS", "4")

STANDARD = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS",
            "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"}
# Theoretical maximum accessible surface per residue, Å² (Tien et al. 2013).
MAX_ASA = {"ALA": 129, "ARG": 274, "ASN": 195, "ASP": 193, "CYS": 167, "GLN": 225, "GLU": 223,
           "GLY": 104, "HIS": 224, "ILE": 197, "LEU": 201, "LYS": 236, "MET": 224, "PHE": 240,
           "PRO": 159, "SER": 155, "THR": 172, "TRP": 285, "TYR": 263, "VAL": 174}


class ModelError(ValueError):
    """The request cannot be modelled as asked (a refusal, not a failure)."""


def residue_name(aa: str) -> str:
    name = (aa or "").strip().upper()
    if name not in STANDARD:
        raise ModelError(f"{aa!r} is not a standard amino acid")
    return name


def build(*, template: str, chain: str, residue: str, ref_aa: str, alt_aa: str, out_dir: str,
          fingerprint: str, ins_code: str = "") -> dict:
    """Model the substitution and write wt.cif, mt.cif and manifest.json to
    `out_dir` (inside UPLOADS_DIR). Returns the manifest. A finished model with
    the same fingerprint is returned as it is."""
    from config import settings

    ref, alt = residue_name(ref_aa), residue_name(alt_aa)
    if ref == alt:
        raise ModelError("the variant does not change the amino acid; there is nothing to model")
    if ins_code:
        raise ModelError("residues with an insertion code are not modelled")
    if not str(residue).lstrip("-").isdigit():
        raise ModelError(f"residue {residue!r} is not a residue number")
    source = safe_path(structures_root() / template, structures_root())
    out = Path(out_dir).resolve()
    if not out.is_relative_to(Path(settings.uploads_dir).resolve()):
        raise ModelError("models are written only inside a submission's upload directory")

    manifest_path = out / "manifest.json"
    with file_lock(out.parent / f".{out.name}.lock"):
        if manifest_path.is_file():
            existing = json.loads(manifest_path.read_text())
            if existing.get("fingerprint") == fingerprint:
                return existing

        started = time.time()
        out.parent.mkdir(parents=True, exist_ok=True)
        work = Path(tempfile.mkdtemp(dir=out.parent, prefix=f".{out.name}."))
        try:
            timings = {}
            for label, mutation in (("wt", None), ("mt", f"{ref}-{residue}-{alt}")):
                t = time.time()
                topology, positions = _relax(_prepare(source, chain, str(residue), ref, mutation), str(residue))
                _write(topology, positions, work / f"{label}.cif")
                timings[label] = round(time.time() - t, 1)
            metrics = compare(work / "wt.cif", work / "mt.cif", chain, int(residue))
            manifest = {
                "fingerprint": fingerprint,
                "protocol": PROTOCOL,
                "template": {"file": template, "sha256": sha256(source), "chain": chain, "residue": str(residue)},
                "mutation": {"ref": ref, "alt": alt, "residue": str(residue)},
                "files": {"wt": "wt.cif", "mt": "mt.cif"},
                "metrics": metrics,
                "parameters": {
                    "forcefield": list(FORCEFIELD), "mobile_radius_angstrom": MOBILE_RADIUS_NM * 10,
                    "restraint_outside": OUTSIDE_K, "restraint_near_backbone": NEAR_BACKBONE_K,
                    "tolerance": TOLERANCE, "max_iterations": MAX_ITERATIONS,
                },
                "versions": _versions(),
                "seconds": timings | {"total": round(time.time() - started, 1)},
                "created_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            }
            (work / "manifest.json").write_text(json.dumps(manifest, indent=1))
            # mkdtemp makes the directory 0700; like the rest of the job's files,
            # it is readable by the web server's user once it is in place.
            for path in work.iterdir():
                path.chmod(0o644)
            work.chmod(0o755)
            if out.exists():
                shutil.rmtree(out)
            work.rename(out)
            return manifest
        finally:
            if work.exists():
                shutil.rmtree(work, ignore_errors=True)


# --- building -----------------------------------------------------------------

def _prepare(source: Path, chain: str, residue: str, ref: str, mutation: str | None):
    from pdbfixer import PDBFixer

    fixer = PDBFixer(filename=str(source))
    chains = list(fixer.topology.chains())
    if chain not in {c.id for c in chains}:
        raise ModelError(f"chain {chain} is not in the template")
    fixer.removeChains([i for i, c in enumerate(chains) if c.id != chain])
    site = [r for r in fixer.topology.residues() if r.id == residue]
    if not site:
        raise ModelError(f"residue {residue} is not modelled in the template")
    if site[0].name != ref:
        raise ModelError(f"the template has {site[0].name} at residue {residue}, not {ref}")
    if mutation:
        fixer.applyMutations([mutation], chain)
    fixer.findMissingResidues()
    fixer.missingResidues = {}          # never build loops the template did not have
    fixer.findNonstandardResidues()
    fixer.replaceNonstandardResidues()
    fixer.removeHeterogens(keepWater=False)
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.0)
    return fixer


def _relax(fixer, residue: str):
    import openmm
    from openmm import CustomExternalForce, LocalEnergyMinimizer, Platform, VerletIntegrator, app, unit

    topology, positions = fixer.topology, fixer.positions
    system = app.ForceField(*FORCEFIELD).createSystem(
        topology, nonbondedMethod=app.CutoffNonPeriodic, nonbondedCutoff=1.2 * unit.nanometer, constraints=None)
    xyz = np.array(positions.value_in_unit(unit.nanometer))
    site = [a.index for a in topology.atoms() if a.residue.id == residue]
    distance = np.min(np.linalg.norm(xyz[:, None, :] - xyz[site][None, :, :], axis=2), axis=1)

    restraint = CustomExternalForce("0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
    for name in ("k", "x0", "y0", "z0"):
        restraint.addPerParticleParameter(name)
    for atom in topology.atoms():
        if atom.element is None or atom.element.symbol == "H":
            continue
        near = distance[atom.index] <= MOBILE_RADIUS_NM
        k = OUTSIDE_K if not near else (NEAR_BACKBONE_K if atom.name in ("N", "CA", "C", "O") else 0.0)
        if k:
            restraint.addParticle(atom.index, [k, *xyz[atom.index]])
    system.addForce(restraint)

    context = openmm.Context(system, VerletIntegrator(0.001), Platform.getPlatformByName("CPU"),
                             {"Threads": str(THREADS)})
    context.setPositions(positions)
    LocalEnergyMinimizer.minimize(context, TOLERANCE, MAX_ITERATIONS)
    return topology, context.getState(getPositions=True).getPositions()


def _write(topology, positions, path: Path):
    from openmm import app

    with open(path, "w") as stream:
        app.PDBxFile.writeFile(topology, positions, stream, keepIds=True)


def _versions() -> dict:
    import openmm
    try:
        from importlib.metadata import version
        pdbfixer = version("pdbfixer")
    except Exception:  # noqa: BLE001 - a version label is not worth failing a model over
        pdbfixer = None
    return {"openmm": openmm.__version__, "pdbfixer": pdbfixer}


# --- comparing ----------------------------------------------------------------

def _residues(path: Path, chain: str) -> dict:
    from Bio.PDB import MMCIFParser
    structure = MMCIFParser(QUIET=True).get_structure("m", str(path))
    return {r.id[1]: r for r in structure[0][chain] if r.id[0] == " "}


def _heavy(residue) -> dict:
    return {a.get_id(): a.coord for a in residue if a.element != "H"}


def _contacts(residues: dict, number: int) -> dict[int, str]:
    site = np.array(list(_heavy(residues[number]).values()))
    out = {}
    for n, residue in residues.items():
        if n == number:
            continue
        atoms = np.array(list(_heavy(residue).values()))
        if atoms.size and np.min(np.linalg.norm(atoms[:, None, :] - site[None, :, :], axis=2)) <= CONTACT:
            out[n] = residue.get_resname()
    return out


def _polar(residues: dict, number: int) -> set[tuple[int, str, str]]:
    """(partner residue, partner atom, partner residue name) of each N/O within
    3.5 Å of the variant residue's N/O, leaving out backbone-to-backbone pairs
    with its sequence neighbours, which every residue has."""
    site = {name: xyz for name, xyz in _heavy(residues[number]).items() if name[0] in "NO"}
    out = set()
    for n, residue in residues.items():
        if n == number:
            continue
        for name, xyz in _heavy(residue).items():
            if name[0] not in "NO":
                continue
            for own, own_xyz in site.items():
                if abs(n - number) == 1 and own in ("N", "O") and name in ("N", "O"):
                    continue
                if np.linalg.norm(xyz - own_xyz) <= POLAR:
                    out.add((n, name, residue.get_resname()))
    return out


def _relative_sasa(path: Path, chain: str, number: int):
    from Bio.PDB import MMCIFParser
    from Bio.PDB.SASA import ShrakeRupley
    structure = MMCIFParser(QUIET=True).get_structure("m", str(path))
    model = structure[0]
    for residue in list(model[chain]):
        for atom in list(residue):
            if atom.element == "H":
                residue.detach_child(atom.get_id())
    ShrakeRupley().compute(model, level="R")
    residue = model[chain][number]
    maximum = MAX_ASA.get(residue.get_resname())
    # float(): Biopython's SASA is a numpy value, which JSON cannot encode.
    return round(float(residue.sasa) / maximum, 3) if maximum else None


def compare(wt_path: Path, mt_path: Path, chain: str, number: int) -> dict:
    wt, mt = _residues(wt_path, chain), _residues(mt_path, chain)
    centre = np.array(list(_heavy(wt[number]).values()))

    near = []
    for n, residue in wt.items():
        atoms = np.array(list(_heavy(residue).values()))
        if n != number and n in mt and np.min(np.linalg.norm(atoms[:, None, :] - centre[None, :, :], axis=2)) <= LOCAL_RADIUS:
            near.append(n)
    pairs = [(wt[n][name].coord, mt[n][name].coord) for n in near for name in _heavy(wt[n]) if name in mt[n]]
    diff = np.array([a - b for a, b in pairs]) if pairs else np.zeros((0, 3))
    moved = [n for n in near if any(np.linalg.norm(wt[n][name].coord - mt[n][name].coord) > 1.0
                                    for name in _heavy(wt[n]) if name in mt[n])]

    wt_contacts, mt_contacts = _contacts(wt, number), _contacts(mt, number)
    wt_polar, mt_polar = _polar(wt, number), _polar(mt, number)

    def residue_list(numbers, names):
        return [{"residue": n, "name": names[n]} for n in sorted(numbers)]

    def polar_list(items):
        return [{"residue": n, "atom": atom, "name": name} for n, atom, name in sorted(items)]

    wt_rsa, mt_rsa = _relative_sasa(wt_path, chain, number), _relative_sasa(mt_path, chain, number)
    return {
        "local_radius": LOCAL_RADIUS,
        "residues_near": len(near),
        "rmsd_local_heavy": round(float(np.sqrt((diff ** 2).sum(axis=1).mean())), 3) if len(diff) else None,
        "residues_moved_over_1A": moved,
        "contacts_gained": residue_list(set(mt_contacts) - set(wt_contacts), mt_contacts),
        "contacts_lost": residue_list(set(wt_contacts) - set(mt_contacts), wt_contacts),
        "polar_gained": polar_list(mt_polar - wt_polar),
        "polar_lost": polar_list(wt_polar - mt_polar),
        "relative_sasa": {"wt": wt_rsa, "mt": mt_rsa},
        "buried": {"wt": wt_rsa is not None and wt_rsa < 0.2, "mt": mt_rsa is not None and mt_rsa < 0.2},
    }
