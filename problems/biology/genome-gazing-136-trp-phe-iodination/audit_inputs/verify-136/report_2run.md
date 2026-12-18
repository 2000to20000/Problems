# Verification of genome-gazing #136 (bacterial Trp/Phe iodination): spectral scoring

Updated Dec 17, 2026, ~3:05 PM ET. Script: `score_mzml_lxml.py` (streaming `gzip` + `lxml.etree.iterparse`, no pyteomics). Post-processing: `annotate_ids.py` adds the deposited MS-GF+ rank-1 ID for each R1_C scan. Manual inspection of individual spectra: `inspect_scans.py`. All scored rows are in `scored_hits.tsv`, and the raw script output is in `score_run.out`. The earlier status note is kept as `report_before_scoring.md`.

## Data scanned (nothing new downloaded)
| Run | File | MS2 spectra |
|---|---|---|
| R1_C (control replicate 1) | `data/Biodiversity_C_Baltica_T240_R1_C_27Jan16_Arwen_15-07-13.mzML.gz` | 43,803 |
| R1_Inf (phage-infected replicate 1) | `data/Biodiversity_C_Baltica_T240_R1_Inf_27Jan16_Arwen_15-07-13.mzML.gz` | 46,519 |

- Both runs are PXD010000, *C. baltica* 18, Q Exactive HCD. The arrays are uncompressed 32-bit.
- Scanning both files took about 17 s.
- PXD053874 (*C. lytica*) was not analyzed: it only has `.raw` files, and no .NET runtime is available to read them.

## Targets
- **SusD:** 195 Trp-containing tryptic peptides from the 13 *C. baltica* 18 SusD/RagB proteins. The #136 page does not name the peptide or site.
- **Controls:** the 30 most abundant unmodified W/Y/F/H peptides in the R1_C MS-GF+ mzid.
- **Cys check:** the 15 most abundant Cys peptides.
- **States searched:** unmodified, +I (+125.89664), +2I (+251.79328), +I+CH2 (+139.91229), +I+HNCO (+168.90245), and for Cys peptides carbamidomethyl and propionamide.
- **Matching:** charges 2+, 3+ and 4+, precursor within ±15 ppm. Precursors selected on the M+1 isotope were also matched and flagged (`iso_offset=1`).
- **Fragment matching:** b and y ions, 1+ and 2+, within ±20 ppm.
- **Strict hit:** at least 6 matched b/y ions, at least 40% of the 2×(n−1) possible b/y positions matched, and precursor within ±10 ppm.

## Why precursor matches alone mean nothing here
With about 1,170 peptide–modification combinations × 3 charges and a ±15 ppm window, thousands of spectra match some target by precursor mass. The loose filter (at least 4 b/y ions and at least 25%) still passes mostly wrong matches:
- Of 33 R1_C SusD "unmodified" hits that passed the loose filter, only 3 are the same peptide that MS-GF+ identified in that scan.
- Example: R1_C scans 29257 and 29375 matched unmodified LELSFEGIRWYDIAR by precursor, but MS-GF+ identifies both as LVQGWEVADLPQPEASK (Q = 0).

So the counts below use the strict filter.

## Results (strict hits, both runs)

| Target set | State | Strict-hit scans R1_C | Strict-hit scans R1_Inf |
|---|---|---|---|
| SusD Trp peptides | unmodified | 14 | 11 |
| SusD Trp peptides | +I | 0 | 0 |
| SusD Trp peptides | +2I | 0 | 0 |
| SusD Trp peptides | +I+CH2 | 0 | 0 |
| SusD Trp peptides | +I+HNCO | 0 | 0 |
| Control W/Y/F/H peptides | unmodified | 457 | 497 |
| Control W/Y/F/H peptides | +I / +2I / +I+CH2 / +I+HNCO | 0 | 0 |

Precursor-match rows before filtering, for reference: SusD +I 469, +2I 70, +I+CH2 559, +I+HNCO 383. None of these reached the strict bar. The best SusD +I row reached by_frac 0.318 (R1_Inf scan 27259, TLWETYYDDIIK, isotope-offset precursor).

### Unmodified SusD Trp peptides with strict hits
Every R1_C scan listed here with an MS-GF+ ID was confirmed by MS-GF+ as that peptide, except the short peptides noted below.

| Protein | Peptide | R1_C scans | R1_Inf scans |
|---|---|---|---|
| A0A0A7K7A9 (SusD) | GWYGLYGDLDTTTDER | 32669 (b7/y14, −2.7 ppm, MS-GF+ confirmed) | 34279 (b7/y14, −2.9 ppm) |
| A0A0A7K7A9 (SusD) | WGDDGLDQLTTTTNWDENNK | 30117 (b8/y11, MS-GF+ confirmed) | 31469 (b9/y13) |
| A0A0A7K2C4 (RagB) | ITEMQAGTDFTQQENYQVWR | 28448, 28485 (both MS-GF+ confirmed) | 29653, 29664, 30096 |
| A0A0A7K786 (RagB/SusD) | AWAYDVFGGEGFNNLPK | 39506 (MS-GF+ confirmed) | 41754 |
| A0A0A7K786 (RagB/SusD) | WEDIDIDNLDYR | 31402 (MS-GF+ confirmed) | 32807 |
| A0A0A7K5P9 (SusD) | WGVAQEVINAYIANEAADINQSDYSR | 43241 (MS-GF+ confirmed) | – |
| A0A0A7K543 | SAASSYLSLVYLTMGEWQK | – | 49361 |
| A0A0A7K2C4 | LELWGEGK (short) | 25493 confirmed; 7176, 23192, 28023 are other peptides per MS-GF+ | 4148, 26253 |
| A0A0A7KBE7 | NIGRATWGAAK (short) | 10825, 16523 are other peptides per MS-GF+ | – |
| A0A0A7K5K2 | HELWPIPDR (short) | 7695 is INAATMIAQSK per MS-GF+ | – |
| A0A0A7KBJ5 | WRNYWDYIR | – | 46684 |

MS-GF+ also identified these SusD Trp peptides unmodified in R1_C, but they fell below the strict bar or were missed: WGDDGLDQLTTTTNWDENNKFFR (scan 36763), TLWETYYDDIIK (31897), and SNPDSPYTSEVVWPAR (48862, 43828). Scan 25356 (ITEMQ..., with an oxidation) was also not matched.

### The best loose "iodinated" candidate is a different peptide
R1_C scan 33717 matched LELSFEGIRWYDIAR +I (3+, 665.2903, −5.3 ppm) with 4 b and 4 y ions. On inspection:
- Only 1 of its top 25 peaks is a b/y ion of that peptide (y1).
- It has no iodotryptophan immonium ion (284.99).
- MS-GF+ assigns it to NSLVPWMNQEGDSFDGAK, with Q = 0.195 (not significant).

It is not evidence of iodination.

### Iodotryptophan diagnostic ion (284.99)
Only 3 of the 2,169 precursor-matched rows for modified targets had this ion above 1% of the base peak. None of those 3 had a supporting b/y ladder (by_frac ≤ 0.19). Unmodified Trp peptides do show the ordinary Trp immonium ion at 159.09, often at 20–100%.

### Cys alkylation check
- HYAHVDCPGHADYVK was found as unmodified Cys in 4 R1_C scans and 4 R1_Inf scans, all strict hits. The R1_C scans are MS-GF+ confirmed.
- Carbamidomethyl: one strict hit, R1_Inf scan 8649, with an isotope-offset precursor. It was not checked by hand.
- Unmodified Cys dominating is consistent with the first-pass finding that these runs were not alkylated with iodoacetamide.

## Verdict
In the two PXD010000 *C. baltica* runs analyzed (one control, one phage-infected), **no SusD Trp peptide shows a credible +125.90 Da (or +2I, +I+CH2, +I+HNCO) form**. Several SusD Trp peptides, including GWYGLYGDLDTTTDER and WGDDGLDQLTTTTNWDENNK from A0A0A7K7A9, are clearly present **unmodified**, confirmed by MS-GF+. The 30 control W/Y/F/H peptides likewise show hundreds of unmodified spectra and zero strict iodinated hits.

Limits:
- Only 2 of the 6 PXD010000 cultures were analyzed, and the #136 site peptide is not named.
- PXD005440 and the second-laboratory set (MSV000098485 / PXD066074) were not checked.
- PXD053874 was not checked.
- A targeted search can miss iodinated peptides whose precursor was selected unusually, or peptides outside the 195-peptide list (for example, non-tryptic or missed SusD peptides).

Within these limits, the spectra do not support the claim that one SusD Trp is iodinated in all of its spectra in these cultures. They show that SusD Trp peptides are detected unmodified.
