"""Each VCF record's identity in its ID column, for tools whose output must be
matched back to EUGLID's alleles: Exomiser, AnnotSV, stranger.

The record is split to one ALT, as the ingester read it, and its ID set to
``chrom|pos|ref|alt|end``. A tool that trims alleles or reports by position
still carries the ID, and Rails turns it back into the allele hash the ingester
stored (VariantIdentity), so two `<DEL>` calls at one position stay two.
"""
from __future__ import annotations

import subprocess
from pathlib import Path


class TaggingFailed(RuntimeError):
    """bcftools could not split or tag the records."""


# The record's identity in the ID column. `|` appears in no allele, including a
# breakend's (`N[chr2:321[`); END is `.` where the record has none.
ID_FORMAT = "%CHROM|%POS|%REF|%FIRST_ALT|%INFO/END"
END_HEADER = '##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant">\n'


def tag_command(source: Path, output: Path, header: Path | None) -> list[list[str]]:
    """Split ``source`` to one ALT per record and write each record's identity
    into its ID column, as bgzipped VCF at ``output``. ``header`` adds the END
    definition to a file whose header lacks one: bcftools checks ``%INFO/END``
    against the header before it applies an added line, so that is a step of its
    own, first."""
    commands = []
    if header:
        commands.append(["bcftools", "annotate", "--no-version", "-h", str(header), "-Ou", str(source)])
    commands.append(["bcftools", "norm", "--no-version", "-m", "-any", "-Ou",
                     "-" if header else str(source)])
    commands.append(["bcftools", "annotate", "--no-version", "--set-id", ID_FORMAT,
                     "-Oz", "-o", str(output), "-"])
    return commands


def declares_end(source: Path) -> bool:
    header = subprocess.run(["bcftools", "view", "-h", str(source)], capture_output=True, text=True, check=False)
    if header.returncode != 0:
        raise ValueError(f"bcftools could not read {source}: {header.stderr.strip()[-300:]}")
    return "##INFO=<ID=END," in header.stdout


def _pipeline(commands: list[list[str]], work_dir: Path) -> None:
    """Run commands as one shell-free pipeline; raise with the stderr of the
    first that failed."""
    logs = [work_dir / f"bcftools-{index}.err" for index in range(len(commands))]
    processes = []
    previous = None
    for command, log in zip(commands, logs):
        with log.open("w") as err:
            process = subprocess.Popen(command, stdin=previous, stdout=subprocess.PIPE, stderr=err)
        if previous is not None:
            previous.close()
        previous = process.stdout
        processes.append(process)
    previous.read()
    previous.close()
    codes = [process.wait() for process in processes]
    for command, code, log in zip(commands, codes, logs):
        if code != 0:
            raise TaggingFailed(f"bcftools {command[1]} could not prepare the VCF: "
                                 + log.read_text(errors="replace").strip()[-500:])
    for log in logs:
        log.unlink(missing_ok=True)


def tag_records(source: Path, work_dir: Path) -> Path:
    """The run's VCF as Exomiser is given it (``tag_command``)."""
    output = work_dir / "input.vcf.gz"
    header = None
    if not declares_end(source):
        header = work_dir / "end-header.txt"
        header.write_text(END_HEADER)
    _pipeline(tag_command(source, output, header), work_dir)
    if header:
        header.unlink(missing_ok=True)
    return output


