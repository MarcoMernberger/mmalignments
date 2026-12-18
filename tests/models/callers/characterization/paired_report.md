# Paired-end tumor-only SNV quantification

**Use AD-derived VAF as a read fraction.** In this experiment it also represented the fraction of supporting fragments when all fragments contributed equally and mates agreed. It did not estimate the number of independent molecules.

## Design and verification

Run `./.venv/bin/python code/mmalignments/tests/models/callers/characterization/paired_snv.py` from the project root. [Executed commands](paired_commands.txt) include temporary paths. The script regenerates the data and removes the working directory after use. [Results](paired_results.tsv) contain all 138 locus/run combinations.

One seeded BAM (17091) contained 33,400 proper pairs across 46 biallelic SNVs, 1 kb apart on a synthetic 46 kb contig with unique canonical 21-mers. Both ends were 150 bases long, MAPQ 60, normally Q40, inward-facing with reciprocal mate positions, signed insert sizes and alternating read-one orientations. Inserts of 360 bp put the site in one mate, inserts of 210 bp in both. Staggered starts varied by up to 20 bases. In the fixed layout all pairs at a site shared the same two starts. Each depth of 100 or 1,000 pairs included zero, one, five and 10% ALT fragments. Fixed-start positive counts at 1,000 pairs had five placements each. Separate controls tested discordance, allele-correlated overlap and selective duplicate flags.

Before calling, Samtools 1.22.1 mpileup counted both mates including marked duplicates, without overlap removal, BAQ or a depth cap. Independent grouping of indexed alignments by query name verified pair geometry, support, duplicate flags and discordant qualities. The design counts and both checks agreed. Each GATK 4.7.0.0 run used the same indexed PASS VCF and the same tumor-only BAM through the Executor, with PCR indel model NONE. Only the cap or duplicate filter changed from the retain run.

## Observations

| Run | Start cap | Exclude flagged duplicates | Emitted | PASS |
|---|---:|---|---:|---:|
| retain | 0 | No | 46 | 26 |
| cap50 | 50 | No | 46 | 19 |
| exclude_dup | 0 | Yes | 46 | 25 |

All 138 post-filter records retained the corresponding raw GT, AD, DP and AF. FILTER is a separate classification. Absence of ALT reads after processing did not imply absence of an emitted record.

- **Uniform coverage.** In retain, AD and DP matched the independently counted covering reads at 46/46 sites. With five ALT fragments among 1,000, non-overlap gave AD 995,5 and DP 1,000. Concordant overlap gave AD 1,990,10 and DP 2,000. Both give 0.5%. All 36 separate, overlapping and fixed-start controls matched the input fragment fraction. This measures contribution to FORMAT fields, not statistical independence of two mates.
- **Mixed coverage.** With five ALT fragments among 1,000, overlap restricted to ALT produced 10/1,005 = 0.995% (+0.495 percentage points). Overlap restricted to REF produced 5/1,995 = 0.251% (−0.249 points). These deliberate stress cases show the direction of weighting bias, not its prevalence.
- **Discordance.** Five conflicting pairs and 95 REF pairs yielded 5/200 = 2.5% despite zero concordant ALT pairs (weak_evidence). Five ALT pairs, 985 REF pairs and ten conflicting pairs yielded 20/2,000 = 1% at ALT/REF qualities 40/40, 40/30 and 30/40. All three passed. Among agreeing pairs alone, 5/990 = 0.505%. That comparison omits conflicts and does not assign them a true allele. No quality-dependent change in AD was evident here.
- **Downsampling.** At fixed starts, DP fell from 200 to 100 at 100 fragments and from 2,000 to 100 at 1,000. At 1,000 fragments, all five one-ALT and all five five-ALT placements lost all ALT evidence. The five 10% placements returned 6%, 4%, 10%, 7% and 14% (mean 8.2%). These are finite observations from one capped run, not estimated dropout probabilities or proof of systematic downward bias. Staggered controls retained all counts. The two mixed cases rose to 16.67% and 4.76% because common starts lost much more evidence than rare starts.
- **Duplicate flags.** Excluding a marked 20% of pairs shifted 1% to 0% when the sole ALT was marked, and 0.5% to 0.125% when four of five were marked. Proportional marking preserved 10%. Marking REF alone shifted 10% to 12.5%. The flags were assigned experimentally, not inferred from molecular barcodes.

## Practical use

For retrospective support at known SNVs, use an indexed PASS resource, `max_reads_per_alignment_start=0`, `disable_read_filter="NotDuplicateReadFilter"` when flags reflect shared amplicon coordinates, and `pcr_indel_model="NONE"` as tested. The latter was held constant. Retain AD, DP, FILTER and missingness. Compute ALT/(REF+ALT) when the denominator is positive. Report query-name-level support and conflicts separately for rare variants or uneven overlap. A nonzero AD or PASS label alone is insufficient to establish a biological subclone.

In the TSV, reads includes non-covering mates. single_ref/alt count fragments with one covering mate, concordant_ref/alt require two agreeing mates. fragment_vaf is NA for discordant designs. resolved_only_vaf excludes conflicts. Deltas are observed minus original, before any cap or duplicate exclusion. Fraction columns use 0–1 units, and delta columns ending in _pp use percentage points. Missing records use NA and missing VCF fields use a dot.

The study tests read recovery under controlled geometry, without UMIs, empirical sequencing errors, real amplification families, primer clipping, mapping ambiguity or indels. Neither unbiased molecule frequencies nor a biological detection threshold can be established here.
