# Validation on the supplied DDA search

The same Comet v2026.03.0 PIN was rescored by all 15 Percolator release tags from 3.5.0 through 4.0.1 on December 1, 2026. Eleven versions produced both target TSVs and target-plus-decoy native XML. The remaining four produced target TSVs. The Comet PIN contained 60,598 targets and 32,909 decoys, each with a distinct PSM identifier. Its SHA-256 was `0fe4eb38968f9800062452c300218254d112d5d4740cc7358fbb2b347b6d1dbc`. Tool selection and search parameters are in the [workflow](workflow.md).

## Default results

Each column uses the native target scores for that level with an inclusive 0.01 q-value cutoff. PSM and peptide counts in this table agreed between TSV and XML whenever both were available. The workflow enabled picked-protein inference and reported duplicate protein accessions. Each row below lists individually tested versions that produced the same counts.

| Percolator versions | PSMs | Peptide IDs | TSV protein groups | XML protein entries |
|---|---:|---:|---:|---:|
| 3.5.0, 3.6.0, 3.6.1, 3.6.2, 3.6.3, 3.6.4, 3.6.5 | 24,766 | 3,410 | 450 | 471 |
| 3.7.0, 3.7.1, 3.8.0, 3.8.1 | 24,800 | 3,385 | 452 | 476 |
| 3.9.0, 3.9.1 | 24,800 | 3,385 | 452 | — |
| 4.0.0, 4.0.1 | 24,819 | 3,386 | 452 | — |

For 4.0.1 the 452 groups contained 453 distinct reported protein accessions. The peptide column below weights each passing native peptide row once. A modified and an unmodified form can have the same bare sequence.

| Verified QC at 1% q | PSMs | Peptide IDs |
|---|---:|---:|
| Distinct bare sequences | 3,673 | 3,215 |
| Median length in amino acids | 13 | 13 |
| Explicitly modified | 2,885 | 189 |
| Multiple protein mappings / mapped | 454 / 24,819 | 79 / 3,386 |
| At least one missed tryptic cleavage | 6,212 (25.03%) | 759 (22.42%) |
| Total missed cleavage sites | 7,364 | 870 |
| Mean missed sites per ID | 0.2967 | 0.2569 |
| IDs with 0 / 1 / 2 missed sites | 18,607 / 5,060 / 1,152 | 2,627 / 648 / 111 |

All 24,819 accepted 4.0.1 PSMs joined to a target PIN row. The charge indicators counted 12,949 at 2+, 9,700 at 3+, 1,852 at 4+ and 318 at 5+. Each agreed with the charge encoded in its Comet ID.

The example's Comet parameter `isotope_error = 2` allows offsets 0, +1 and +2. The closest allowed mass accounted for 23,101, 1,528 and 190 PSMs respectively. Using the PIN masses, the median signed residual was **+0.235 ppm**, the median absolute residual was **0.802 ppm**, and the nearest-rank 95th percentile of absolute residuals was **4.312 ppm**. POUT rounds observed and calculated masses separately. For the 3.8.1 example this yielded a median absolute residual of 0.826 ppm from XML and 0.802 ppm from the corresponding PIN.

Of the 452 accepted 4.0.1 TSV protein groups, **95 (21.0%)** had exactly one accepted bare peptide sequence and zero had none. This calculation first intersects each group's native inference evidence with the peptide forms passing the separate peptide cutoff. It then counts distinct bare sequences within that group.

## Independent checks

After running the [local workflow](workflow.md), run the verifier from the repository root.

```sh
python3 scripts/verify_results.py work/rel-*
```

The verifier invokes the CLI as a separate process. For each format it performs three checks with independent cutoffs, giving 78 complete report comparisons. The first uses all default confidence cutoffs. The second uses PSM, peptide and protein PEP cutoffs of 0.01, 0.02 and 0.03. The third uses PSM PEP 0.005, peptide q-value 0.02 and protein PEP 0.015. The checks cover native-only and PIN-augmented reports, two sets of allowed isotope offsets and disabled charge inference. The verifier exits on any mismatch and prints a result line for each successful comparison.

- Select targets using the native target TSVs or the XML decoy flag. Require each PSM or peptide to match a target Comet PIN entry by ID or modified sequence. Apply decimal comparisons to the confidence values recorded in the input.
- Read the number of missed sites and peptide length from Comet’s independent `enzInt` and `PepLen` features. Aggregate these upstream measurements to verify the whole histogram, total, affected fraction, mean and median length. Inspect the PIN’s variable mass annotations for bare-sequence counts and explicitly modified IDs. [Comet PIN writer](https://github.com/UWPR/Comet/blob/v2026.03.0/CometSearch/CometWritePercolator.cpp)
- Compare the native PSM and peptide accessions to the original Comet mappings. Count distinct protein accessions and TSV group identifiers directly from passing protein inference records.
- Check charge histograms against the PIN's one-hot charge fields. Compute isotope offsets and residuals from the printed mass pairs using decimal arithmetic. Compare the full offset distribution, signed and absolute medians and nearest-rank 95th percentile to the CLI.
- Join the protein TSV's `peptideIds` to passing modified peptide forms before collapsing repeated backbones by group. Check the fraction of singleton groups, including groups with zero passing sequences in the denominator. Native XML omits group IDs.
- Compare all of these values with the JSON emitted by the CLI. Hand-calculated regression tests additionally exercise cutoffs at equality, missing levels, decoy exclusion, differing XML protein q-value fields, modified sequences, nontryptic rules and terminal rendering. Run them with `python3 -m unittest discover -s tests`.

## Native format differences found by the audit

**Protein q-values and grouping.** The TSV protein writer emits empirical q-values and a group identifier. These picked-protein XML runs emit model-estimated q-values and omit the group identifier. This accounts for the different protein columns in the table. An XML that includes `q_value_emp` uses that empirical value in the summary. [Percolator protein writers](https://github.com/percolator/percolator/blob/rel-3-08-01/src/ProteinProbEstimator.cpp#L434-L495)

**Precision at the cutoff.** Percolator 3.5.0 exported one PSM with PEP 0.0100042 in TSV and 0.01000 in XML. It therefore passes an inclusive 0.01 PEP cutoff only in the XML report. The audit evaluates each export from its printed values. The version's XML peptide writer likewise rounds one peptide PEP of 0.0100001 to 0.01000. [Percolator score writers](https://github.com/percolator/percolator/blob/rel-3-05/src/Scores.cpp)

**Missing protein mappings in 3.6.0 TSV.** This release’s PSM and peptide TSV writer skips the first mapped accession and duplicates the second. A singleton yields a blank field. At default confidence the TSV consequently reports 17 multi-accession PSMs among 457 with a visible mapping, while its XML reports 457 among 24,766. The verifier reproduces the writer’s accession order from the PIN and checks it against every affected TSV record. Use the XML for complete mapping information from 3.6.0. [Percolator 3.6.0 TSV writer](https://github.com/percolator/percolator/blob/rel-3-06/src/PSMDescription.cpp#L74-L82)

**Training diagnostics.** The 4.0.1 example log reports 24,815 test-set PSMs during cross-validation. The final exported table contains 24,819 accepted PSMs. The log figure sums the fold-level test counts before final scoring. [Percolator cross-validation](https://github.com/percolator/percolator/blob/rel-4-00-01/src/CrossValidation.cpp#L320-L329)
