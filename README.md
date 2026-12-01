# Percolator search result summary

A single-file Python tool for checking a DDA proteomics search. It reports accepted peptide-spectrum matches (PSMs), peptides and proteins, followed by digestion and peptide-quality metrics. Copy `percolator_summary.py` anywhere and run it with Python 3.7 or later. It uses only the standard library.

## Summarize a search

For Percolator 3.05 through 3.08.1, pass the native Percolator output XML (POUT, produced by `-X` or `--xmloutput`).

```sh
python3 percolator_summary.py result.xml
```

All supported versions accept the native target result tables. Percolator 3.09 and later use this route. Supply whichever levels you have, using a separate file from the same search for each level.

```sh
python3 percolator_summary.py \
  --psms target.psms.tsv --peptides target.peptides.tsv --proteins target.proteins.tsv
```

On the supplied example, the Percolator 4.0.1 report reads in part

```text
Target results                               PSMs           Peptides
Accepted IDs                               24,819              3,386
Distinct bare sequences                     3,673              3,215
Median length (aa)                             13                 13
Explicitly modified                 2,885 (11.6%)         189 (5.6%)
Multi-protein / mapped          454/24,819 (1.8%)    79/3,386 (2.3%)

Trypsin digestion
With missed cleavage                6,212 (25.0%)        759 (22.4%)
Total missed sites                          7,364                870
Mean missed sites / ID                       0.30               0.26
IDs with 0 / 1 / 2+ sites  18,607 / 5,060 / 1,152  2,627 / 648 / 111

452 protein groups · 453 distinct accessions
```

Each level defaults to **q-value ≤ 0.01**. Select a q-value or posterior error probability (PEP) separately for each level. For instance, this uses 1% PSM PEP and 0.5% peptide q-value, and leaves the protein cutoff at its default.

```sh
python3 percolator_summary.py result.xml --psm-pep 0.01 --peptide-qvalue 0.005
```

Use `--format json` for full-precision fractions and the exact missed-cleavage histogram. The text report uses color on a terminal, adjusts its columns to the available width and works in a pipe. Set `NO_COLOR` or use `--color never` to disable styling. Both input formats support gzip via the `.gz` suffix. Run `python3 percolator_summary.py --help` for every option.

## Reading the numbers

| Measure | Interpretation |
| --- | --- |
| Accepted IDs | One passing target row at the named confidence level. Peptide-level results come from Percolator's peptide scoring. Distinct modification states can occupy separate rows. A PSM count weights repeated observations of a peptide. |
| Distinct bare sequences | Number of different amino acid sequences among that column's accepted rows, after removing flanking residues and explicit modifications. I and L remain distinct. Each column has its own cutoff and population. |
| Median length and modifications | Length in residues and fraction of accepted rows with an explicit sequence annotation. Fixed modifications enter the modified fraction only if the exporter writes them in the peptide string. |
| Multi-protein / mapped | Rows listing two or more distinct protein accessions, as a fraction of accepted rows with at least one mapping. This includes every accession on an accepted target row, including a decoy accession if the exporter lists one alongside a target. |
| Missed cleavages | Number of internal bonds matching the selected enzyme rule. The report gives the count and fraction of IDs with at least one site, total sites, mean sites per accepted ID (including zeros), and counts of IDs with zero, one or two-plus sites. |
| Protein groups, entries and accessions | TSV counts distinct passing `ProteinGroupId` values. POUT supplies protein entries without group IDs. Both count the distinct accessions in passing entries, expanding Percolator's comma-separated protein names. Literal commas in singleton accessions are ambiguous in this representation. |

**Digestion.** The default is trypsin, which cleaves after K or R unless followed by P. Use `--enzyme trypsin/p` to include KP and RP, `lys-c` or `arg-c` for cleavage after K or R respectively with the same proline exception, or `none` to omit digestion metrics. The count measures potential cleavage sites in the bare sequence and ignores modification-dependent effects on digestion. For example, `R.AKRPQK.A` has one missed tryptic site after the internal K. The RP bond is blocked and the terminal K has no following residue within the peptide.

**Confidence and file provenance.** The tool applies inclusive cutoffs to the values written in each file. POUT often rounds scores more aggressively than TSV, which can change borderline calls. For proteins the TSV q-value is empirical. In XML the tool prefers `q_value_emp` when present and otherwise uses `q_value`, the model estimate. The text report identifies the source. NaN scores are excluded when that score is selected. A missing level is shown as unavailable, while a supplied level with zero passing rows has count zero.

Percolator 3.06.0 omits many protein mappings from its TSVs. Use its POUT XML to measure mapping ambiguity. [Validation details](docs/validation.md)

Use the TSVs from `--results-psms`, `--results-peptides` and `--results-proteins`. PSM and peptide TSVs share a header and target and decoy TSVs share a schema, so the file's origin matters. For mixed XML, the tool reads each record's native decoy flag. If a TSV was exported with a custom `--protein-name-separator`, pass the same delimiter with `--protein-separator`. Protein inference must have been run to report protein-level identifications.

## Development and verification

```sh
python3 -m unittest discover -s tests -v
```

The production readers stream native records into per-level accumulators. Memory use depends primarily on the number of distinct accepted sequences and protein identifiers. Parser regressions and hand-counted CLI tests use small synthetic records, so they run without the search engines or the example data.

The example workflow downloads and runs the native programs locally. The real-data audit reads Comet's PIN features independently and compares them with the CLI's JSON output. The repository excludes example data, downloaded tools and search products. See the [local search workflow](docs/workflow.md) and the [version matrix and validation results](docs/validation.md).
