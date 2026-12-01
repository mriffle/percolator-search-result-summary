#!/usr/bin/env python3
"""Run the pinned Comet search or rescore its PIN with a local Percolator.

Run setup_tools.py first. Results and command logs stay under work/.
See docs/workflow.md for the example-specific search assumptions.
"""

import argparse
import hashlib
import json
import re
import shlex
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LOCAL = ROOT / ".local"
WORK = ROOT / "work"
DATA = ROOT / "example-dda-data"
PIN = WORK / "comet" / "example.pin"


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def execute(command, folder, log_name):
    """Capture stdout, stderr, working directory, and replayable command."""
    command = list(map(str, command))
    with (folder / log_name).open("w") as log:
        print(f"cd {shlex.quote(str(folder))}\n{shlex.join(command)}", file=log, flush=True)
        subprocess.run(command, cwd=folder, stdout=log, stderr=subprocess.STDOUT, check=True)


def target_decoy_fasta(source, output):
    """Copy target sequences and append a full-length reversed partner for each.

    Both engines must see the same decoy sequences during protein inference.
    A FASTA accession is the first whitespace-delimited word of the header.
    """
    with source.open() as src, output.open("w") as dst:
        accession = None
        sequence = []
        for line in src:
            if line.startswith(">"):
                if accession:
                    print(">DECOY_" + accession, "".join(sequence)[::-1], sep="\n", file=dst)
                accession = line[1:].split()[0]
                if accession.startswith("DECOY_"):
                    raise ValueError("Expected a target-only example FASTA")
                sequence = []
            else:
                sequence.append(line.strip())
            print(line.rstrip(), file=dst)
        if accession:
            print(">DECOY_" + accession, "".join(sequence)[::-1], sep="\n", file=dst)


def comet(threads):
    folder = PIN.parent
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "sha256.json").unlink(missing_ok=True)
    binary = LOCAL / "bin" / "comet"
    source_fasta = DATA / "example.fasta"
    fasta = folder / "target-decoy.fasta"
    target_decoy_fasta(source_fasta, fasta)
    spectra = DATA / "example.mzML"
    execute([binary, "-p"], folder, "defaults.log")
    params = (folder / "comet.params.new").read_text()
    # Keep one winner per charge hypothesis from the concatenated FASTA,
    # retaining all mapped accessions for downstream protein inference.
    overrides = {
        "database_name": str(fasta),
        "decoy_search": 0, "decoy_prefix": "DECOY_",
        "output_pepxmlfile": 0, "output_percolatorfile": 1,
        "num_output_lines": 1, "num_threads": threads,
        "max_duplicate_proteins": -1,
    }
    for name, value in overrides.items():
        params, matches = re.subn(rf"^{name} = .*", lambda _: f"{name} = {value}", params, flags=re.M)
        if matches != 1:
            raise ValueError(f"Expected one {name} setting in Comet defaults.")
    (folder / "comet.params").write_text(params)
    execute([binary, "-Pcomet.params", "-Nexample", spectra], folder, "search.log")
    files = [binary, source_fasta, fasta, spectra, folder / "comet.params", PIN]
    (folder / "sha256.json").write_text(json.dumps({str(f): sha256(f) for f in files}, indent=2) + "\n")


def percolator(tag):
    """Generate target tables, plus target+decoy POUT when the CLI supports it."""
    folder = WORK / tag
    folder.mkdir(parents=True, exist_ok=True)
    command = json.loads((LOCAL / "commands" / f"{tag}.json").read_text())
    help_text = subprocess.run(command + ["--help"], capture_output=True, text=True)
    help_text = help_text.stdout + help_text.stderr
    if "--results-proteins" not in help_text:
        raise RuntimeError(f"{tag} could not display its help: {help_text[:500]}")
    (folder / "help.txt").write_text(help_text)
    fasta = PIN.parent / "target-decoy.fasta"
    options = ["--seed", "1", "--num-threads", "1", "--search-input", "concatenated",
               "--picked-protein", fasta, "--protein-decoy-pattern", "DECOY_",
               "--protein-report-duplicates"]
    for level in ("psms", "peptides", "proteins"):
        options.extend([f"--results-{level}", f"target.{level}.tsv"])
    if "--no-analytics" in help_text:
        options.append("--no-analytics")
    outputs = [folder / f"target.{level}.tsv" for level in ("psms", "peptides", "proteins")]
    if "--xmloutput " in help_text:
        options.extend(["--xmloutput", "result.xml", "--decoy-xml-output"])
        outputs.append(folder / "result.xml")
    manifest = folder / "sha256.json"
    manifest.unlink(missing_ok=True)
    execute(command + options + [PIN], folder, "percolator.log")
    files = [Path(command[-1]), PIN, fasta, *outputs]
    manifest.write_text(json.dumps({str(f): sha256(f) for f in files}, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["comet", "percolator"])
    parser.add_argument("tags", nargs="*", help="Percolator release tags (default: all installed)")
    parser.add_argument("--threads", type=int, default=8, help="Comet search threads")
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("threads must be positive")
    if args.stage == "comet":
        if args.tags:
            parser.error("release tags apply only to the percolator stage")
        comet(args.threads)
    else:
        tags = args.tags or sorted(i.stem for i in (LOCAL / "commands").glob("*.json"))
        if not tags:
            parser.error("no Percolator tools installed; run setup_tools.py first")
        for tag in tags:
            if not re.fullmatch(r"rel-[0-9]+(?:-[0-9]+)+", tag):
                parser.error(f"invalid release tag {tag}")
            print(f"Running {tag}", flush=True)
            percolator(tag)
