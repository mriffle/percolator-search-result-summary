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

To include the higher-precision precursor masses and explicit charge states from the original Comet search, supply its PIN alongside the results. This command runs against the local example.

```sh
python3 percolator_summary.py \
  --psms work/rel-4-00-01/target.psms.tsv \
  --peptides work/rel-4-00-01/target.peptides.tsv \
  --proteins work/rel-4-00-01/target.proteins.tsv --pin work/comet/example.pin
```

The Percolator 4.0.1 report then reads in part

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

PSM precursors
Charge  2+ 52.2% · 3+ 39.1% · 4+ 7.5% · 5+ 1.3%
Mass error (ppm)  signed median +0.23 · abs. median 0.80 · abs. P95 4.31
Isotope offsets considered 0, +1, +2 (1,718/24,819 PSMs shifted)

452 protein groups · 453 distinct accessions
Groups with one accepted peptide  95/452 (21.0%)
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
| Groups with one accepted peptide | Fraction of **all passing TSV protein groups** supported by exactly one distinct accepted amino acid sequence. The tool intersects each group's native `peptideIds` with passing peptide-level identifications at the modified-sequence level, then collapses modification states of the same sequence. Groups with zero surviving peptides stay in the denominator. This requires both target tables and the protein-to-peptide evidence column. |

**Precursor charge.** Percentages use accepted PSMs with an available charge. With `--pin`, the tool joins the search input to the results by PSM ID and reads charge indicators such as `Charge2` and `Charge3`. Without explicit charge, the tool can infer it when all passing IDs follow Comet's `run_scan_charge_rank` convention. The report labels inferred charges. Use `--no-comet-ids` for another exporter that uses similar identifiers with a different meaning. [Comet PIN format as written by the search engine](https://github.com/UWPR/Comet/blob/v2026.03.0/CometSearch/CometWritePercolator.cpp)

**Precursor mass accuracy.** POUT XML can provide observed and calculated precursor masses directly. For a standard Percolator PSM TSV, supply the matching PIN. For each accepted PSM with both masses, the tool subtracts the allowed isotope offset that puts the observed mass closest to the calculated mass, using approximately 1.003355 Da per isotope. These are inferred offsets on the precursor mass scale. The signed error is the corrected mass difference divided by calculated mass, multiplied by one million. Median signed error measures bias. The median and nearest-rank 95th percentile of absolute errors measure typical and upper-tail deviation.

The default offsets `0,1,2` match the example search. Set `--isotope-offsets` to the offsets your search allowed, for example `--isotope-offsets=0` for monoisotopic-only searches or `--isotope-offsets=-1,0,1` for a search permitting either direction. The text report shows the offsets used and any partial coverage. JSON also gives charge counts and the inferred isotope-offset histogram.

**Digestion.** The default is trypsin, which cleaves after K or R unless followed by P. Use `--enzyme trypsin/p` to include KP and RP, `lys-c` or `arg-c` for cleavage after K or R respectively with the same proline exception, or `none` to omit digestion metrics. The count measures potential cleavage sites in the bare sequence and ignores modification-dependent effects on digestion. For example, `R.AKRPQK.A` has one missed tryptic site after the internal K. The RP bond is blocked and the terminal K has no following residue within the peptide.

**Confidence and file provenance.** The tool applies inclusive cutoffs to the values written in each file. POUT often rounds scores more aggressively than TSV, which can change borderline calls. For proteins the TSV q-value is empirical. In XML the tool prefers `q_value_emp` when present and otherwise uses `q_value`, the model estimate. The text report identifies the source. NaN scores are excluded when that score is selected. A missing level is shown as unavailable, while a supplied level with zero passing rows has count zero.

Percolator 3.06.0 omits many protein mappings from its TSVs. Use its POUT XML to measure mapping ambiguity. [Validation details](docs/validation.md)

Use the TSVs from `--results-psms`, `--results-peptides` and `--results-proteins`. PSM and peptide TSVs share a header and target and decoy TSVs share a schema, so the file's origin matters. For mixed XML, the tool reads each record's native decoy flag. If a TSV was exported with a custom `--protein-name-separator`, pass the same delimiter with `--protein-separator`. Protein inference must have been run to report protein-level identifications.

## Development and verification

```sh
python3 -m unittest discover -s tests -v
```

The production readers stream native records into per-level accumulators. Computing exact precursor-error percentiles retains measurements for the accepted PSMs, and group support uses peptide identities from the two target tables. Parser regressions and hand-counted CLI tests use small synthetic records, so they run without the search engines or the example data.

The example workflow downloads and runs the native programs locally. The real-data audit reads Comet's PIN features independently and compares them with the CLI's JSON output. The repository excludes example data, downloaded tools and search products. See the [local search workflow](docs/workflow.md) and the [version matrix and validation results](docs/validation.md).
