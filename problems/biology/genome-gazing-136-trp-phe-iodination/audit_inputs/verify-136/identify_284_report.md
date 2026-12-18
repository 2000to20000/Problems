# Identification of the three recurring m/z 284.988 precursors (PXD010000)

Status: two of the three are identified from the MS2 ladders. The third (1444.362, 3+) is not identified. The full-proteome search did not finish (see Limits).

## Database
- The PXD010000 mzid search DB is `ID_005665_...fasta`, 7540 sequences = 3167 target `tr|A0A0A7...` *C. baltica* 18 proteins + decoys + contaminants (ALBU, keratins, TRYP, CTRA). Sequences are not embedded in the mzid.
- Downloaded NCBI RefSeq protein FASTAs:
  - `identify284/GCF_000468615.1_Cbal18_1.0.faa`: 3871 proteins
  - `identify284/GCF_000468615.2_ASM46861v2.faa`: 3921 proteins
- Contaminants: `identify284/contaminants.fa`, 10 UniProt entries (bovine/pig trypsin, BSA, human albumin, keratins K1C10/K1C9/K2C1/K22E, beta-lactoglobulin, chymotrypsinogen). The cRAP download returned 404.
- The UniProt proteome stream for UP000030786 returned 0 bytes.

## Identity
| precursor | scans (all 6 runs) | identity | evidence |
|---|---|---|---|
| 1387.444 Da, 2+ (m/z 694.729) | R1_C 33367, R1_Inf 34962, R2_C 34395, R2_Inf 34671, R3_C 34951, R3_Inf 35256 | **GTDWGDNGVWR + I on W4**, calc 1387.44424 | precursor -1.2 to +0.2 ppm; 10-11 of 20 b/y positions within 20 ppm in each of the 6 runs |
| 1388.427 Da, 2+ (m/z 695.221) | R1_C 34124, R1_Inf 35827, R2_C 35208, R2_Inf 35501, R3_C 35772, R3_Inf 36115 | **GTDWGDDGVWR**, same peptide with **N7 deamidated**, + I on W4, calc 1388.42825 | 10-11 of 20 positions; precursor -2.1 to +0.4 ppm across the 6 runs |
| 1444.362 Da, 3+ (m/z 482.461) | R1_C 33381, R1_Inf 34949, R2_C 34421, R2_Inf 34675, R3_C 34898, R3_Inf 35194 | **unidentified** | shares the C-terminal ions b2 159.077, y1 175.119, y2 361.198, y3 460.267, y4 517.289 and y5 631.333 with GTDWGDNGVWR (6/20 positions), and has 284.988 at 8-9% and Trp immonium 159.092 at 31%. Its mass is +56.918 vs 1387.444 and +55.935 vs 1388.427. Neither difference was explained |

Protein: **WP_029444996.1**, annotated "membrane protein" in GCF_000468615.1 and "RagB/SusD family nutrient uptake outer membrane protein" in GCF_000468615.2. Context: `...ELLIPTR|GTDWGDNGVWR|Q...`, so the peptide is fully tryptic. This protein was **not** in the 13-protein UniParc SusD/RagB list. Only 12 of those 13 sequences occur in RefSeq v2, which has 28 RagB/SusD-annotated proteins. WP_029444996 is one of the ones the UniParc pull missed. The earlier MS-GF+ rank-1 assignment, CMDCGIPFCHSGC, was not significant (Q 0.21-1.0) and has no Trp.

## De novo read (R1_C 33367)
y ladder from the C-terminus, with the residue added at each step:
- 175.1189 (y1 R)
- 361.1985 (+W)
- 460.2650 (+V)
- 517.2883 (+G)
- 631.3311 (+N)
- 746.3576 (+D)
- 803.3787 (+G, base peak)
- 1115.3539 (**+311.975 = W + I**)
- 1230.3850 (+D)

The complementary b ions are b2 159.0763, b3 274.1030 and b4 586.0776. b4 carries the +I, and b3 does not, which puts the iodine on W4 and not on W10. Scoring W10+I matches only 3/20.

The 1388.427 spectrum has the same ladder, except that y5-y9 are +0.984 while y1-y4 and the b ions are unchanged. That puts the deamidation on N7.

Retention times: the 1387.444 form elutes at 61.4-62.2 min and the deamidated form at 62.8-63.5 min, about 1.3 min later, consistently in all 6 runs. The 1444.362 3+ elutes with the 1387.444 form (61.3-62.2 min). In the preceding MS1, 694.729 shows a 2+ envelope (+0.5017) and 482.461 shows a 3+ envelope (+0.335).

R2_C scan 33225 (M 1389.4401) was picked up only by the M+1 isotope-offset allowance. It has 0% 284.988 and 2/20 matches, so it is not this peptide.

## Effect on #136
The strongest recurring 284.988 carriers are a real iodinated Trp peptide from a RagB/SusD-family protein that the earlier 13-protein candidate list did not include. So the earlier "zero credible SusD iodinated hits" result does not cover the whole SusD/RagB family. It does not by itself confirm #136's "iodinated in all 28 of its spectra" wording either. **The unmodified form (1261.5476 Da, and 1262.5316 Da for the deamidated form) was not searched across the 6 runs**, so the iodinated-vs-unmodified ratio is unknown.

## Not done
- The full-proteome targeted/open search (`search_proteome.py`) was killed for memory on its first run. The rewrite was aborted before it produced output. No proteome-wide candidate table exists.
- The other 284.988 >= 5% spectra (for example the M 2079-2085 3+ cluster) were extracted but not searched.
- 1444.362 is unidentified.
- The unmodified-counterpart counts were not done.

## Files (identify284/)
- `extract_targets.py` produces `target_scans.tsv` (69 scans), `target_peaks.tsv` (peaks >= 1% base) and `target_ms1_envelope.tsv`.
- `top40_R1C_three_precursors.tsv` holds the top 40 peaks of R1_C scans 33367, 34124 and 33381.
- `search_proteome.py` is incomplete and produced no output.
- FASTAs: the two RefSeq .faa files and `contaminants.fa`.
