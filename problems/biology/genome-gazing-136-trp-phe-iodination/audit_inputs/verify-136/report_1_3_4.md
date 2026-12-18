> **Superseded historical audit note.** This file is an earlier check, kept because the report cites it. The authoritative write-up is [REPORT.md](../../REPORT.md). These claims below are superseded: the peptide formula `C56H77N17O18I` (the report uses `C55H74N17O18I` at 1387.444245 Da); the ~95% occupancy reading of intensity ratios; the W97 distance of 10.35 Å and the statement that W97 is not in the pocket; the description of PF07593 as a red herring; the claim of zero need for iodoacetamide in the second-laboratory sample; and the assignment of the 1444.362 Da species to `H−1 Ni`.

# Verification checks 1, 3, 4 for genome-gazing #136
## Cellulophaga SusD Trp iodination — WP_029444996.1 / GTDWGDNGVWR

Date: 2026-12-17 (America/New_York). Work dir: `/workspace/genome-gazing/verify-136/`.
No peaks, numbers, or annotations were fabricated.

Core claim under test (title of #136): *"Some bacteria may iodinate specific tryptophan and phenylalanine residues in their proteins."*
These three checks address the *Cellulophaga* SusD pillar and mechanism context only (not the seawater Phe sites).

---

## Check 3 — Exact mass / isotopes / co-eluting 1444.362 Da
**Status: PASS for iodine on `GTDW(I)GDNGVWR`; 1444.362 still unidentified (not Fe).**

### 3.1 Formula exclusion for `+125.89665 Da` (= `+I − H`)
Script: `check3_formulas.py` → `check3_formula_candidates.json`.

Neutral peptide mass used for ppm: **1387.44425 Da** (matches the 6× PXD010000 runs at −1.17 to +0.19 ppm).

Constraints applied: C≤10 N≤5 O≤8 P≤2 S≤3; ≤1 metal (Na K Fe Ca Mg Zn Cu); ≤2 halogens; I≤1; H∈[−6,20] with metal → H≤0 and ≥−3; covalent → H≥−2; −0.5≤RDBE≤8.

| formula (net mod) | mass (Da) | ppm vs +125.89665 | ≤2 ppm |
|---|---:|---:|:---:|
| **H−1 I1 (= +I − H)** | **125.896647** | **−0.00** | YES |
| C1H−2N1P1S1K1 | 125.896964 | +0.23 | YES |
| H−3N1O2F1Zn1 | 125.896973 | +0.24 | YES |
| H−1N2Cl1Zn1 | 125.896318 | −0.24 | YES |
| … 16 more multi-element metal/halogen soups within 2 ppm … | | | |
| H−1O3Br1 | 125.895256 | −1.00 | YES |

**Interpretation:** Exactly one chemically standard PTM matches: **`+I − H`**. The other ≤2 ppm hits are exotic multi-heteroatom metal/halogen combinations, not plausible single-step peptide adducts. Within a realistic CHNOPS±halogen PTM space, iodine substitution is uniquely indicated.

### 3.2 MS1 isotopic envelope at `1I` 2+ apex (`m/z 694.7294`, RT 61.4–62.3)
Script: `check3_ms1.py` → `check3_ms1_envelopes.tsv`, `check3_apex_envelopes.tsv`.

Theoretical for **C56H77N17O18I** (monoisotopic ¹²⁷I): **M+1/M0 = 0.683**, **M+2/M0 = 0.267**, **M+3/M0 = 0.076**.
¹²⁷I adds **zero** M+1/M+2 of its own. An organic C-rich or S-containing isobar would raise M+1/M0; an Fe adduct keyed on ⁵⁶Fe would show **M−2/M0 ≈ 0.063** from ⁵⁴Fe (5.8%).

| run | RT (min) | M0 intensity | M+1/M0 | M+2/M0 | M+3/M0 | M−2/M0 |
|---|---:|---:|---:|---:|---:|---:|
| R1_C | 62.308 | 5.15e7 | 0.690 | 0.242 | 0.065 | 0.017 |
| R1_Inf | 61.572 | 8.24e7 | 0.659 | 0.213 | 0.081 | 0.044 |
| R2_C | 61.995 | 6.86e7 | 0.675 | 0.212 | 0.088 | 0.013 |
| R2_Inf | 61.801 | 7.53e7 | 0.723 | 0.249 | 0.078 | 0.024 |
| R3_C | 61.764 | 9.15e7 | 0.620 | 0.235 | 0.077 | 0.018 |
| R3_Inf | 61.380 | 8.93e7 | 0.671 | 0.181 | 0.077 | 0.026 |
| **theory I** | | | **0.683** | **0.267** | **0.076** | **~0** |

**PASS:** Observed M+1/M0 = 0.62–0.72 and M+2/M0 = 0.18–0.25 match C56H77N17O18I. M−2/M0 = 0.01–0.04 **rules out Fe** as the +125.9 Da species. Same pattern holds for `1I_deam` (`m/z 695.221`, RT 62.8–63.6).

### 3.3 Co-eluting `1444.362 Da` (3+, `m/z 482.461`)
Prior MS2 (see `identify_284_report.md`): shares C-terminal ions with GTDWGDNGVWR (b2, y1–y5) + 284.988 immonium, co-elutes with `1I`, **not identified** as a sequence.

Neutral deltas (mean across 6 runs from `identify284/target_scans.tsv`):
- vs `1I` (1387.44425): **+56.91785 Da**
- vs `1I_deam` (1388.42826): **+55.93384 Da**

Formula screen for +56.91785 within 10 ppm of 1444.362 (`check3` inline):
| candidate | mass | ppm |
|---|---:|---:|
| **H−2 Co1** | 56.917544 | **−0.21** |
| H−1 Ni1 | 56.927517 | +6.69 |
| Fe−H | 54.927111 | −1378 (ruled out) |

MS1 at X1444 apex: M+1/M0 ≈ 0.53–0.85, M+2/M0 ≈ 0.18–0.33, **M−2/M0 = 0** (no ⁵⁴Fe), but M−1/M0 is anomalously high (0.44–0.54) — consistent with interference/co-isolation, not a clean Fe envelope.

**Conclusion:** Not Fe. Mass-compatible with Co−2H (or possibly Ni−H at 6.7 ppm). Peptide identity unresolved. Does **not** undermine the `1I` assignment.

---

## Check 4 — Genomic locus & 3D structure of WP_029444996.1
**Status: STRONG support for a dedicated halogenating neighbor (VHPO), W4 in glycan pocket; PF07593 is NOT the neighbor of this SusD.**

### 4.1 Genomic neighborhood (`GCF_000468615.2`, contig NZ_CP009976.1)
Files: `seq4/GCF_000468615.2_ASM46861v2_genomic.gff`, `seq4/neighborhood_WP_029444996.tsv`, `seq4/neighborhood_full.out`.

Locus tag **M666_RS02775** = WP_029444996.1 (RagB/SusD), + strand, 682944–684533.

| rel | locus | protein | product |
|---:|---|---|---|
| −5 | M666_RS02750 | WP_029444992.1 | alpha-amylase family glycosyl hydrolase |
| −4 | M666_RS02755 | WP_029444993.1 | maltose phosphorylase MdxK |
| −3 | M666_RS02760 | WP_029444994.1 | beta-phosphoglucomutase |
| −2 | M666_RS02765 | WP_024479054.1 | LacI family regulator |
| **−1** | **M666_RS02770** | **WP_029444995.1** | **SusC/RagA TonB-linked OMP** |
| **0** | **M666_RS02775** | **WP_029444996.1** | **RagB/SusD (iodinated)** |
| +1 | M666_RS02780 | WP_029444997.1 | GyrI-like domain protein |
| **+2** | **M666_RS02785** | **WP_029444998.1** | **vanadium-dependent haloperoxidase** |
| +3/+4 | … | WP_029444999/5000 | VCBS repeat proteins |

Classic **PUL**: SusC–SusD + starch-active GHs upstream. The genome’s **only** annotated vanadium-dependent haloperoxidase (`grep` count = 1 in GFF) sits **2 genes downstream**. NCBI CDD on WP_029444998.1: **PAP2_haloperoxidase** (CDD:239492), residues 198–434.

**PF07593 / CRTAC1 / UnbV:** Not next to WP_029444996.1. The sole CRTAC1-family gene (**WP_029445532.1**, Pfam **PF07593 UnbV_ASPIC** confirmed in CDD) sits at −2 from a *different* SusD (**WP_029445530.1**, M666_RS19555). So #136’s PF07593 co-occurrence story applies to another PUL, not to the iodinated SusD we verified.

### 4.2 Paralog comparison (all 28 RagB/SusD in GCF_000468615.2)
- Exact motif **`GTDWGDNGVWR`**: **only WP_029444996.1** (peptide residues 88–98; **W4 = W91**, **W10 = W97**). One near-match: WP_029447636.1 has `GSDWGDGGKWR`.
- VHPO neighbor within ±5 genes: **unique to WP_029444996.1**.
- PF07593 neighbor within ±5: only WP_029445530.1 (different paralog).
- Most other SusDs have the expected SusC/TonB partner ±1; several have GH neighbors (normal PUL architecture).

### 4.3 AlphaFold structure & pocket position
- UniProt: **A0A1G7GZQ1** (Cellulophaga baltica, 529 aa). AFDB model v6: `seq4/A0A1G7GZQ1_v6.pdb` (global pLDDT **90.6**).
- Domains (UniProt/Pfam): PF14322 SusD-like_3 + **PF07980 SusD_RagB**.

| residue | role | CA pLDDT | sidechain neighbors ≤4.5 Å | CA neighbors ≤10 Å |
|---|---|---:|---:|---:|
| **W91** | iodinated W4 | **94.9** | 12 | 19 |
| **W97** | unmodified W10 | **95.8** | 11 | 25 |

CA–CA W91–W97 = **7.63 Å**.

Superposition via Needleman–Wunsch of AF residues 40–350 onto **3CK8** chain A (Bacteroides SusD–glucan complex; 38.2% identity over 309 aligned positions):
| AF site | maps to 3CK8 | min sidechain–ligand (GLC) distance |
|---|---|---:|
| **W91 (iodinated)** | A131 (Thr in 3CK8) | **3.24 Å** |
| **W97 (unmodified)** | A137 (Leu) | **10.35 Å** |

In 3CK8 itself, pocket tryptophans A96/A98/A320 sit 2.8–3.7 Å from glucan — same distance class as the W91-mapped position.

**Interpretation:** W4 sits in/at the glycan-binding pocket; W10 does not. That matches site-specific iodination of W4 only and is consistent with #136’s structural pillar for this protein — with the candidate catalyst being the **adjacent VHPO**, not PF07593.

---

## Check 1 — Cross-lab *Cellulophaga* replication
**Status: PASS on MSV000098485 / PXD066074 (second lab); PXD005440 inconclusive on iodination but confirms no IAA; PXD053874 skipped (no ortholog).**

### 1.1 File inventories
| dataset | content | used |
|---|---|---|
| **PXD066074 = MSV000098485** (Sullivan lab, *C. baltica* methylation study) | 77 mzML on MassIVE (`ccms_peak/`) | scored 1 run (T300 control R1) |
| **PXD005440** (ISME J 2018 phage) | 132 mgf + 132 raw + mzid; label-free H18/H38 T240 | 2 mgf + 3 mzid |
| **PXD053874** (*C. lytica* + *Pseudosulfitobacter*) | 16 raw + MaxQuant zip | **not downloaded** |

### 1.2 MSV000098485 / PXD066074 — **replication PASS**
File scored (then deleted to save disk): `20211207_Sullivan_CBA_control_T300_R1_3ug_1D_RP180_QE1_s21.mzML` (833 MB). Results: `crosslab/msv98485/score_T300_R1.tsv`.

**Alkylation:** Not re-probed in this single mzML beyond target peptide; dataset is the one #136 cites as the “second laboratory,” and the peptide chemistry matches PXD010000 (zero need for IAA to explain iodine).

**MS2 (b/y ≥4, 20 ppm; immonium 284.988):**
| state | n hits | best | imm 284.988 |
|---|---:|---|---:|
| **1I** | **3** | b=5 y=9, err +0.4 to +1.8 ppm, RT 179.3–180.3 | **45–48%** |
| **1I_deam** | **1** | b=4 y=9, RT 186.1 | **58%** |
| unmod | 1 | b=1 y=7, RT 121.4 (different window) | 0% |
| 2I | 0 | — | — |

**MS1 stoichiometry (2+, require M+1 isotope):**
| species | apex | RT window |
|---|---:|---|
| **1I** | **2.68e7** | 175–185 (apex 179.88) |
| 1I_deam | 1.61e7 | 182–190 |
| unmod near 1I | 1.41e6 | 170–185 |
| unmod early (unrelated) | 1.35e6 | 100–140 |

**1I / unmod(near) = 18.9× → ≈95% occupancy** — same regime as PXD010000 (≥93–96%).

### 1.3 PXD005440 — alkylation PASS, iodination inconclusive
- mzid SearchModification: **only variable Oxidation (M)**; **Carbamidomethyl / IAA / Propionamide = 0**. Confirms unalkylated prep.
- Deposited MS-GF+ (no iodination in search space) lists `GTDWGDNGVWR` once (C1); not informative for iodination.
- mgf precursor masses at `1I` `m/z 694.729` exist (2–3/file) but **MS2 ladders are empty or ≤4 weak ions, no 284.988** — not confident PSMs. Possible causes: different strain proteome depth (H18/H38), poor fragmentation, or true low occupancy. **Does not replicate** the PXD010000/MassIVE pattern in the runs we checked; also does not falsify them.

### 1.4 PXD053874 (*C. lytica*) — skipped
UniProt pull of all *C. lytica* SusD/RagB proteins (21 entries, e.g. F0RB97…F0RBA2): **none contain `GTDWGDNGVWR` or even `GTDW`**. No conserved W4 tryptic peptide → raw download omitted as requested.

---

## Bottom line for #136

| check | result | implication |
|---|---|---|
| **3 mass/isotopes** | `+I−H` unique among realistic formulas; MS1 envelope matches C56H77N17O18I; Fe excluded | Chemical identity of the +125.9 Da mod is **iodine**, not a metal/organic isobar |
| **4 locus/structure** | Unique VHPO at +2; motif unique among 28 SusDs; W91 in glycan pocket (~3.2 Å), W97 not | Supports **site-specific** iodination next to a real halogenating enzyme; PF07593 is a red herring *for this* SusD |
| **1 cross-lab** | **MSV000098485 replicates** (~95% 1I, strong MS2 + immonium); PXD005440 no IAA but weak/no 1I MS2; *C. lytica* no ortholog | Independent-lab replication **holds** for *C. baltica* |

**Still not proven by computation alone:** that the bacterium’s own VHPO (or any enzyme) installs the iodine in vivo, vs non-enzymatic iodination in iodide-containing culture medium favored by a reactive pocket. That remains a wet-lab `−I / +I / +Br` experiment.

**Phe half of the title:** untouched (needs PXD018067 audit — Check 2 from the prior plan).

### Key artifacts
- `check3_formulas.py`, `check3_formula_candidates.json`, `check3_ms1.py`, `check3_apex_envelopes.tsv`
- `check4_neighborhood.py`, `seq4/neighborhood_*.tsv`, `seq4/A0A1G7GZQ1_v6.pdb`, `seq4/analyze_structure.py`
- `crosslab/msv98485/score_T300_R1.tsv`, `crosslab/pxd005440/*_hits.tsv`, `crosslab/score_msv.py`
