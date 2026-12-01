# Reproduce the example DDA search

The two development scripts put native tools in `.local/` and write search results to `work/`. The standalone summary runs on Python's standard library and can read results produced elsewhere.

## Run the matrix

Use x86-64 Debian 12 with Python 3.8+, Git, curl, CA certificates, dpkg-deb, Make and a C++ toolchain with OpenMP (Debian's `build-essential`). The tested host used Python 3.11 and GCC 12.2. Allow several GB of disk space for tools, builds, and eleven full XML exports. Put the target-only database and spectra at `example-dda-data/example.fasta` and `example-dda-data/example.mzML`.

```sh
python3 scripts/setup_tools.py --jobs 4
python3 scripts/run_example.py comet --threads 24
python3 scripts/run_example.py percolator
python3 scripts/verify_results.py work/rel-*
```

To run just the oldest and newest releases, pass `rel-3-05 rel-4-00-01` as positional arguments to both the setup script and the `percolator` stage. The latter defaults to every installed tag. Comet runs once for the whole matrix. Each Percolator invocation uses the same PIN and concatenated FASTA. Rerunning a stage replaces its local output files.

## Search configuration

The test uses Comet v2026.03.0 (revision fa08489), the latest published release on December 1, 2026. Setup verifies the binary's SHA-256. The runner asks this binary to generate its own defaults and writes the resolved search parameters to `work/comet/comet.params`. [Comet release](https://github.com/UWPR/Comet/releases/tag/v2026.03.0)

- The example contains Orbitrap Eclipse high-resolution MS2 spectra and 4,511 target FASTA entries. The runner interleaves each entry with its full-length reverse under a `DECOY_` accession, then supplies this exact database to both programs.
- The search uses fully tryptic peptides (K/R cleavage except before P), up to two missed cleavages, 5–50 residues, ±20 ppm precursor tolerance, 0.02 Da fragment bins, fixed carbamidomethyl C and variable oxidation of M. These are search assumptions for this example.
- Comet searches MS2 and writes the top candidate per precursor-charge hypothesis, with all associated accessions. It searched 109,371 spectra and produced 93,507 PIN rows, including 60,598 targets and 32,909 decoys. A second 24-thread Comet run reproduced every PSM ID, label and peptide in the same order, with small differences in the native `lnNumSP` or `lnExpect` features on three rows. The oldest and newest Percolator versions reproduced the same default identification counts with both PINs. Reuse one PIN for comparisons across versions. The PIN SHA-256 in the audited run was `0fe4eb38968f9800062452c300218254d112d5d4740cc7358fbb2b347b6d1dbc`.
- Percolator uses a concatenated search, picked-protein inference against the same FASTA, explicit decoy prefix, and duplicate-protein reporting. The runner fixes the seed at 1 and requests a single SVM training thread. Native settings for score calibration and inference vary by release.

## Formats and versions

| Upstream versions | Output |
| --- | --- |
| 3.05, 3.06 through 3.06.5, 3.07 and 3.07.1, 3.08 and 3.08.1 | Native Percolator XML (POUT) including decoys, plus target PSM, peptide and protein TSVs |
| 3.09, 3.09.1, 4.00 and 4.00.1 | Target PSM, peptide and protein TSVs |

The runner checks each binary's help for `--xmloutput` and requests `--decoy-xml-output` when available. After native XML removal in 3.09, the retained `--pepxml-output` option has no effect. The 4.x help explicitly labels it ignored. For the supplied example with 3.05, POUT gives 471 target protein records at estimated q ≤ 0.01, while the corresponding TSV gives 450 groups at empirical q ≤ 0.01. The independent audit checks the scores serialized in each format. [Percolator releases](https://github.com/percolator/percolator/releases)

Three tags lack individual Linux release assets. Setup builds their pinned upstream commits. For 3.07 and 3.08.1, the upstream `XML_SUPPORT` build switch governs reading XML input. The default build still writes native XML from the Comet PIN. The 3.07 tag prints version 3.06.0 in its banner. Preserve the tag and commit in provenance. The next release corrected the version string. [Upstream 3.07.1 release](https://github.com/percolator/percolator/releases/tag/rel-3-07-01)

## Files and maintenance

| Path | Contents |
| --- | --- |
| `scripts/tools.lock.json` | Official release URLs, SHA-256 checksums, source commits and pinned OS packages |
| `.local/bin/`, `.local/percolator/` | Comet and extracted Percolator release binaries |
| `.local/debian/`, `.local/noble/` | Build dependencies and private runtime for binaries built on Ubuntu 24.04 |
| `.local/src/`, `.local/build/` | Source checkouts, compiler output and per-tag build logs |
| `.local/commands/<tag>.json` | Local argument vector for launching a provisioned Percolator |
| `work/comet/` | Target-decoy FASTA, resolved parameters, logs, PIN and checksums |
| `work/<tag>/` | Full native help, command log, target tables, optional `result.xml` and successful-run checksums |

Setup uses `dpkg-deb -x` to unpack dependencies into the project and launches recent release binaries through their private ELF loader. It builds source-only tags with local CMake and Boost. For versions that fetch Eigen, it verifies the checkout against the upstream 3.4.0 commit. To diagnose a failure, inspect `.local/build/<tag>/build.log`, `work/comet/search.log`, or `work/<tag>/percolator.log`.

To extend coverage, inspect both the [Percolator tags](https://github.com/percolator/percolator/tags) and [releases](https://github.com/percolator/percolator/releases). Add the release asset and checksum or source commit to the lock, run the new tag on the same PIN, and rerun the independent verifier. Refresh the Comet pin separately when changing the search engine, then rerun every Percolator against that search.
