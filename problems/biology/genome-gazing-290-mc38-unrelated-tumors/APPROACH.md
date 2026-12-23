# Approach for Genome Gazing #290

Status: planned, not run. This locks the DNA-first pipeline and decision rules agreed on December 21, 2026, the fourth-tumor protocol added later on December 21, 2026, which lets the harness handle the fourth tumor without waiting for a decision, and the true / false / undecidable mapping for the core claim (section 4.7). It adds no new scientific claims. Facts taken from the conjecture page are marked "(page)".

## 1. Question

**Core claim:** public samples labeled MC38 derive from at least four unrelated tumors (groups A, B, C and a rare fourth tumor).

**Historical sub-claim (separate, not targeted):** the rare fourth tumor is the original 1975 Colon 38. Public data can at most show consistency with dimethylhydrazine-induced colon cancer. It can be refuted if the fourth group turns out to be another known line (for example CMT-93 or CT26) that is mislabeled as MC38.

Page facts used for orientation:

- Groups are named tumors A, B and C and the fourth tumor. Each has a different Kras or Trp53 mutation (page).
- SHP2 G503V is in A and KRAS G13R is in C (page).
- The fourth tumor carries Apc nonsense mutations, while B and most C stocks have Apc missense changes (page).
- Only 1 of 666 markers outside Kras and Trp53 is shared between groups; the page says that one is probably an RNA-editing site in Rpa1 (page).
- A and B differ at 100 of 7,442 germline sites (1.3%); two stocks of A differ at 0 of 12,221 (page).
- Main stated limitation: the groups could still be sublines of one tumor if variant filtering removed shared founding mutations. The page's method discarded variants that occurred in normal cells or repeatedly in unrelated lines (page). This is why the planned re-call uses no recurrence filter.
- Two lines described as sarcomas shared 391 mutations with group C, and another line carried some of B's markers (page).
- Fourth-tumor data on the page: `PRJNA698537` (SRP304099, GSE165889) and `PRJNA1378553` (SRP653953), described on the page as two in vivo studies. A third study, GSE203597, was matched on expression arrays alone (page).
- Reference: GRCm39 and GENCODE M23 transcripts (page).

## 2. Known data constraint and the locked fourth-tumor protocol

### 2.1 Data constraint (checked December 21, 2026, metadata only)

ENA run reports for the two fourth-tumor BioProjects ([metadata/ena_4th_tumor_bioprojects_runs.tsv](./metadata/ena_4th_tumor_bioprojects_runs.tsv)):

- `PRJNA698537`: 9 runs, all RNA-Seq, all tumor samples ("mc38 tumors ..."). Three are non-targeting controls: `SRR13594944` (NTC1, about 3.0 GB), `SRR13594945` (NTC2, about 3.2 GB), `SRR13594946` (NTC3, about 3.4 GB). The other six are GAD1 shRNA knockdown tumors.
- `PRJNA1378553`: 69 runs, all RNA-Seq; 35 tumor samples and 34 blood samples. The tumor vehicle controls are `SRR36390739`–`SRR36390743` ("Tumour, Vehicle, 120 h"); the blood vehicle controls are `SRR36390773`–`SRR36390777` ("Blood, Vehicle, 120 h").

So neither project has DNA (WES/WGS), and neither is in vitro. Public MC38 DNA runs do exist elsewhere ([metadata/ena_mc38_dna_candidates.tsv](./metadata/ena_mc38_dna_candidates.tsv), 68 candidate runs), but none is labeled as the fourth tumor, and group labels for these candidates are not established. Whether any of them belongs to the fourth group is for Stage 0/1 to establish from the data, not to assume. Nothing in this folder establishes that a DNA run of the fourth tumor exists.

### 2.2 Locked fourth-tumor protocol (default; no decision from Jake needed)

**Primary path: DNA-first. Always run.**

1. Lock and settle groups A, B and C, the positive control and the negative controls on pure in vitro DNA only. This settles unrelated-tumor status among A, B and C on its own, recorded as `abc_result`.
2. In Stage 0/1, actively look for any public DNA run that the Stage 1 fingerprint assigns to the fourth tumor. Fourth-tumor fingerprint: Apc nonsense mutation(s), plus markers consistent with an intestinal, dimethylhydrazine-type tumor, and no match to the A/B/C drivers (no SHP2 G503V as in A; KRAS G13R not the primary assignment, as in C; Kras and Trp53 alleles distinct from those of A, B and C). Search beyond the two named BioProjects: DNA runs of Cellosaurus MC38 stocks (CVCL_B288), studies citing Colon 38 or dimethylhydrazine, any DNA deposited alongside the expression-array match GSE203597, and any DNA candidate in `metadata/ena_mc38_dna_candidates.tsv` whose markers fall outside A, B and C. Record every search and its result in `results/gates.md`, including searches that find nothing.
3. If a DNA fourth-tumor candidate is found and passes Gate 1, or is flagged at Stage 1 for failing the `Apc` nonsense check on partial/streamed reads, carry it into Stage 2 for full download and full-depth alignment before making any track decision (asymmetric cost: dropping loses the only DNA path to a `true` verdict, while flagging costs bounded compute). Only after the full-depth call can it be dropped; if confirmed at full depth, keep it in the DNA matrix, judge the fourth tumor on DNA (`dna_*` labels in section 4.2), and set `fourth_tumor_track: dna_found`, otherwise drop it and switch to `rna_fallback`.

**Fallback path: bounded RNA secondary track. Always defined; run when no DNA fourth-tumor run is found.** Set `fourth_tumor_track: rna_fallback`.

4. Do not leave the fourth tumor untested without saying so. Include the RNA track:
   - Lock 1–2 high-depth NTC tumor RNA runs from `PRJNA698537` (prefer the NTC controls `SRR13594944`, `SRR13594945`, `SRR13594946`), or a vehicle tumor run from `PRJNA1378553` (`SRR36390739`–`SRR36390743`). Do not use drug-treated or knockdown runs as the primary fourth-tumor sample.
   - Optionally use one matched blood RNA run from `PRJNA1378553` (prefer a vehicle blood run) only as the host germline reference for that in vivo animal. Never treat blood RNA as tumor somatic data.
   - Cap RNA downloads. Prefer one pair of files of about 3–4 GB (a single NTC run is about 3.0–3.4 GB). Do not download all 69 runs of `PRJNA1378553`.
   - Call coding SNVs only (GENCODE CDS BED), with no recurrence filter. Compare the RNA sample pairwise with the A/B/C DNA samples only at sites that are callable in the DNA sample (depth ≥ 20x) and covered in the RNA sample (RNA depth ≥ 10x). Do not use VAF ≥ 0.25 to define clonality in RNA, because allele-specific expression skews RNA allele fractions; count a shared site when the same alternate allele is present in the RNA at VAF ≥ 0.10.
   - Use a splice-aware aligner (`STAR` two-pass, or `HISAT2`) for RNA, not plain `minimap2`/`bwa-mem2`. Split reads at `N` CIGAR operations (`SplitNCigarReads` or equivalent) before `bcftools mpileup`.
   - Exclude likely RNA-editing sites from shared-SNV counts: A>G (I-to-G read as A>G on the transcript strand) changes that are absent from every DNA sample, and any site annotated as an editing site. Report how many sites were excluded. The page notes one shared marker that is probably an RNA-editing site in Rpa1.
   - Mark every RNA row in the matrices as RNA/in vivo. RNA comparisons never support germline conclusions: in vivo tumor RNA contains host reads, and expressed-gene coverage is uneven.
5. Stage 3 must include the RNA power calculation (section 4.5) whenever `fourth_tumor_track` is `rna_fallback`.

Record the track in `results/gates.md` and in the `notes` of the fourth-tumor rows of `samples.tsv`, as `fourth_tumor_track=dna_found` or `fourth_tumor_track=rna_fallback`.

If the fingerprint of the RNA runs does not match the fourth tumor (for example, the NTC tumors carry A, B or C drivers), say so: those runs are then not the fourth tumor, and the fourth-tumor result is `rna_inconclusive` with the reason recorded.

## 3. Pipeline and gates

### Stage 0: metadata lock (no read downloads)

- Query NCBI SRA / ENA metadata for MC38 WES/WGS runs, the fourth-tumor BioProjects, DNA sources listed in section 2.2 step 2, and controls or candidate lines B16F10, MCA205, CMT93 and CT26.
- Target a manifest of 10–12 pure in vitro DNA runs, preferring WES over WGS: two stocks each of A, B and C where available, any DNA run fingerprinted as the fourth tumor, and controls. Include CMT93 and CT26 DNA controls when public in vitro DNA exists for them, because the fourth-tumor line-swap check needs them.
- Reject in vivo and graft samples from the DNA analysis. The only exception is the RNA secondary track in section 2.2, whose rows are labeled `assay=RNA`, `in_vitro=no` and `fourth_tumor_track=rna_fallback`.
- Write `samples.tsv` using the columns in [samples.tsv.template](./samples.tsv.template): `run_accession`, `bioproject`, `group_label` (A, B, C, 4th, control, or positive_control), `assay` (WES, WGS, RNA), `in_vitro` (yes, no, unknown), `notes`.
- Record the ENA FASTQ URLs and MD5s for each locked run (in `notes` or a sidecar `metadata/locked_urls.tsv`).
- **Gate 0 passes** when pure in vitro DNA runs are locked for A, B and C (two stocks each where available), the negative controls, and the positive control (two independent stocks of one group, ideally A), and every DNA row has a group label with its evidence recorded. Gate 0 passes whether or not the fourth tumor has DNA. Record `fourth_tumor_track: dna_found` or `fourth_tumor_track: rna_fallback` in `results/gates.md`. Gate 0 does not stop for a missing fourth-tumor DNA run and does not wait for a decision.

### Stage 1: fast fingerprint

- Before full downloads and alignment, check the marker loci on each run: `Kras`, `Trp53`, SHP2 (`Ptpn11`) G503V, `Apc`, chrM, chrY, `Nnt`, and `Crb1` rd8.
- Use the smallest sufficient data: for example, ENA provides FASTQ files that can be streamed and filtered to reads matching the marker loci, or a partial download. Do not download full WGS runs for this step.
- Apply the same marker check to unassigned DNA candidates to look for a fourth-tumor DNA run (section 2.2 step 2). For the RNA track, check the same markers on the chosen RNA runs to confirm they match the fourth tumor.
- **Gate 1:** each run carries the markers expected for its assigned group and looks like clean cell-line material (DNA rows). Reassign or drop A, B, C and control runs that fail, and record why. Do not drop a fourth-tumor DNA candidate that fails the `Apc` nonsense marker check on partial/streamed reads: log it in `results/gates.md` as a Stage 1 flag and proceed to a full download and full alignment of that candidate in Stage 2 before any track decision is made (asymmetric cost: dropping loses the only DNA path to a `true` verdict, while flagging costs bounded compute). Only after the full-depth Stage 2 call can a fourth-tumor DNA candidate be dropped and the track switched to `rna_fallback`.

### Stage 2: single deterministic calling script

- One reproducible script: `minimap2` or `bwa-mem2`, then `bcftools mpileup`/`call`, against GRCm39, with the Mouse Genomes Project variant set used for standard mouse germline masking. RNA rows follow the RNA rules in section 2.2.
- Pairwise DNA comparisons use only common callable sites: depth ≥ 20x in both samples. Clonal means VAF ≥ 0.25.
- **No recurrence filter.** Only standard germline masking. A shared founding mutation must not be removed because it appears in several samples.
- Outputs in `results/`:
  - `pairwise_snv_matrix.tsv`: shared unfiltered clonal SNVs per pair (square, symmetric, integer counts). Put the number of common callable sites per pair in a sidecar `results/pairwise_callable_sites.tsv` so the matrix stays a plain count matrix. The matrix covers every run in `samples.tsv`, including RNA rows on the fallback track.
  - `pairwise_indel_matrix.tsv`: shared exact somatic indels per pair.
  - `germline_substrain.tsv`: germline discordance per pair, chrM, sex/chrY, and C57BL/6J vs 6N markers (`Nnt`, `Crb1` rd8). Mark RNA rows as not usable for germline conclusions.
  - `sbs96_signatures.tsv`: 96-context substitution counts per sample.
  - On `rna_fallback`: `results/rna_fourth_power.tsv` (section 4.5).
- Also write `results/verdict.json` (see section 5).

### Stage 3: adversarial audit

A separate pass tries to break the verdict before `REPORT.md` is written:

- Recompute pairwise overlap with zero filters: raw `bcftools` intersection at common ≥ 20x sites.
- **Mandatory on `rna_fallback`:** compute the RNA power calculation in section 4.5 and write `results/rna_fourth_power.tsv`. Check the RNA-editing exclusions and the host-read check.
- Check whether any of A, B, C or the fourth group matches a known non-MC38 syngeneic line (B16F10, MCA205, CMT93, CT26, or others found in SRA/CCLE). The fourth tumor vs CMT93/CT26 check is mandatory when those controls are in the manifest, on either track.
- Check that host-stroma DNA is not behind any germline split (only pure in vitro DNA counts for germline conclusions).
- Run `python3 scripts/verify290.py` and write `REPORT.md` and `REPRODUCE-290.md`.

## 4. Decision rules

Thresholds below are the planning values agreed on December 21, 2026, plus the RNA thresholds in section 4.5. They are expectations for what the matrices should look like, not measurements.

The run ends with one primary output: `core_claim` = `true`, `false` or `undecidable`, for the core claim only ("public samples of the mouse cancer line MC38 may derive from at least four unrelated tumors"). The A/B/C DNA result, the fourth-tumor result and the historical sub-claim are recorded in their own fields and never replace the ternary. Section 4.7 gives the mapping.

### 4.1 Positive control (must pass first)

Two independent stocks of one group (A1 vs A2):

- 500–2,000+ shared exact clonal somatic SNVs (Jaccard about 0.4–0.9).
- Dozens of identical somatic indels.
- Discordant germline sites under 0.05%.
- Identical chrM and sex.

If the positive control fails, the pipeline is not calibrated and `core_claim` is `undecidable`.

### 4.2 Pairwise relationship labels

Every relationship is judged at common callable sites with no recurrence filter.

**DNA vs DNA** (pure in vitro DNA on both sides; depth ≥ 20x in both; clonal = VAF ≥ 0.25):

- `unrelated`: shared unfiltered clonal SNVs ≤ max(10, 2 × observed negative-control overlap) with Jaccard < 0.01, 0 shared exact non-homopolymer somatic indels (homopolymer slippage indels in MSI lines do not disqualify `unrelated`), and either a germline split in pure in vitro DNA (clear homozygous-reference vs homozygous-alternate discordance of ≥ 50–500 autosomal SNPs, and/or distinct chrM, C57BL/6J vs 6N markers `Nnt` or `Crb1` rd8, or chrY) or ≥ 500 callable clonal somatic SNVs in both samples at common ≥ 20x sites (so two unrelated tumors from the same inbred C57BL/6J substrain and sex are not forced into `gray`).
- `trunk`: the two samples share a clonal trunk of ≥ 50 identical non-hotspot somatic SNVs, or ≥ 25 identical non-hotspot somatic SNVs corroborated by ≥ 2 shared exact non-homopolymer somatic indels and no germline split. They are diverged sublines of one tumor.
- `gray`: anything else, for example shared SNVs between the `unrelated` ceiling and the `trunk` floor without indel corroboration, shared non-homopolymer indels without reaching the `trunk` floor, or low-overlap pairs with < 500 callable clonal SNVs and no germline split.

**Fourth tumor on DNA** (`fourth_tumor_track: dna_found`), compared with each of A, B and C:

- `dna_unrelated`: `unrelated` against A, B and C.
- `dna_related`: `trunk` with A, B or C.
- `dna_mislabeled_known_line`: the fourth-tumor sample shares > 300 clonal SNVs with a known non-MC38 line (CMT93, CT26 or another line found in the audit), so it is not an MC38 tumor.
- `dna_fails_clonality`: the fourth-tumor sample is not a clonal tumor, for example normal mouse colonic mucosa mixed with tumor, or too few clonal somatic SNVs to fingerprint.
- `dna_gray`: anything else.
- `not_assessed`: not tested.

A known-line match takes precedence over `dna_unrelated`.

**Fourth tumor on RNA** (`fourth_tumor_track: rna_fallback`): use the section 4.5 labels unchanged (`rna_supports_unrelated`, `rna_consistent_unrelated`, `rna_subline_signal`, `rna_inconclusive`, `not_assessed`), plus `rna_mislabeled_known_line` when the RNA sample matches CMT93 or CT26.

Supporting evidence, recorded but not required: a line swap, where one of A, B or C shares > 300–1,000 clonal SNVs with a known non-MC38 line (for example group C matching a known MCA sarcoma such as MCA205). This does not by itself change the count of unrelated tumors.

### 4.3 A/B/C result (`abc_result`)

Judged on pure in vitro DNA only, from the three cross-group pairs among A, B and C:

- `confirmed`: all three pairs are `unrelated`. A, B and C are three unrelated tumors.
- `refuted`: at least one pair is `trunk`. A, B and C contain at most two unrelated founding tumors.
- `partial`: no pair is `trunk`, but at least one pair is `gray`.
- `not_run`: A, B and C were not all assessed on DNA, or the positive control failed.

### 4.4 Confirmed and refuted patterns (evidence level)

These describe the matrices. Section 4.7 turns them into the ternary.

- **Four unrelated tumors:** `abc_result: confirmed`, and the fourth tumor is `dna_unrelated` on pure in vitro DNA, or `rna_supports_unrelated` meeting every section 4.5 condition. The RNA case is expected to be rare, because RNA cannot show a germline split. Report it as RNA/in vivo evidence for the fourth tumor, never as a DNA result.
- **Shared trunk across the tested groups:** unfiltered in vitro DNA shows a shared clonal trunk across A, B, C and the fourth tumor (≥ 50–500+ identical non-hotspot somatic SNVs plus shared exact somatic indels), and the 1.3% germline difference disappears in pure in vitro DNA. That would mean the original recurrence filter erased the trunk and host stroma or RNA artifacts produced the split.
- **Fewer than four founding tumors:** `abc_result: refuted` (at most two founding tumors among A, B and C, so at most three even if the fourth tumor is unrelated), or the fourth tumor is `dna_related`, `rna_subline_signal`, `dna_mislabeled_known_line`, `rna_mislabeled_known_line` or `dna_fails_clonality` (the fourth group adds no fourth unrelated tumor). On the RNA track, `rna_subline_signal` means the RNA sample shares coding SNVs with one of A, B or C at ≥ 50% of the subline expectation.

### 4.5 RNA fourth-tumor track: power calculation and labels

Write `results/rna_fourth_power.tsv` with one row per DNA group X in {A, B, C} (and per negative control), with at least these columns: `group`, `rna_run`, `clonal_coding_snvs_in_X`, `rna_covered_fraction_of_X_sites`, `common_callable_sites`, `observed_shared_coding_snvs`, `expected_if_subline`, `expected_if_unrelated`, `editing_sites_excluded`, `host_alt_fraction_in_blood`.

- `clonal_coding_snvs_in_X`: clonal somatic coding SNVs called in the DNA sample of group X.
- `rna_covered_fraction_of_X_sites`: fraction of those sites with RNA depth ≥ 10x in the fourth-tumor RNA sample.
- `expected_if_subline`: `clonal_coding_snvs_in_X` × `rna_covered_fraction_of_X_sites` × (fraction of X's clonal coding SNVs recovered in a second DNA stock of X, from the positive control, or 1.0 if X has only one stock). Also give a range using the observed recovery.
- `expected_if_unrelated`: shared coding SNVs between X and an unrelated DNA negative control (for example B16F10), restricted to the same RNA-covered sites. Also compute the observed shared count between the RNA sample and the negative controls.
- Host check: for shared sites, report the alternate fraction in the optional blood RNA reference. Sites that are alternate in blood are host germline and are excluded from tumor somatic counts.

Fourth-tumor labels on the RNA track (`fourth_tumor_result`):

- `rna_supports_unrelated`: for every group X, `expected_if_subline` ≥ 30 (otherwise the test has too little power), observed shared coding SNVs ≤ max(5, 2 × `expected_if_unrelated`) and ≤ 10% of `expected_if_subline`, the RNA sample carries Apc nonsense mutation(s) and Kras/Trp53/SHP2 drivers that do not match A, B or C, and the RNA sample does not match CMT93 or CT26.
- `rna_subline_signal`: observed shared coding SNVs with one group are ≥ 50% of `expected_if_subline` for that group.
- `rna_mislabeled_known_line`: the RNA sample matches CMT93 or CT26.
- `rna_consistent_unrelated`: the observed counts are low and the markers fit the fourth tumor, but one condition for `rna_supports_unrelated` is not met (for example Apc nonsense not callable in RNA).
- `rna_inconclusive`: anything else, including `expected_if_subline` < 30 for any group, a marker fingerprint that does not match the fourth tumor, or heavy host contamination.

Gray zone for DNA: why a gray zone is expected to be small. Two unrelated carcinogen-induced tumors sharing even 50 exact non-hotspot somatic SNVs by chance is extremely unlikely, and a tumor with thousands of founding SNVs cannot lose its whole clonal trunk through LOH or aneuploidy. Both statements are reasoning, not measurements from this folder.

### 4.6 Historical sub-claim

Report `consistent`, `inconsistent`, `refuted` or `not_assessed`. On the RNA track, base it only on the SBS96 spectrum (C>T-rich, as expected for dimethylhydrazine), Apc nonsense mutations, and intestinal expression markers in the RNA. Never report it as proven. The historical sub-claim is never an input to `core_claim`.

### 4.7 Mapping to true / false / undecidable

Apply these steps in order. The first step that matches sets `core_claim`.

1. **`undecidable`** if `positive_control_passed` is not `true`. Scope `none`.
2. **`false`** if `abc_result` is `refuted`. A, B and C hold at most two founding tumors, so the public samples tested hold at most three unrelated tumors. Scope `abc_only` if the fourth tumor was not assessed; otherwise `four_groups`.
3. **`false`** if `fourth_tumor_result` is `dna_related`, `rna_subline_signal`, `dna_mislabeled_known_line`, `rna_mislabeled_known_line` or `dna_fails_clonality`. The fourth group adds no fourth unrelated tumor, and A, B and C can contribute at most three. Scope `four_groups`.
4. **`true`** if `abc_result` is `confirmed` and the fourth tumor is established as unrelated to A, B and C: `fourth_tumor_result: dna_unrelated` with `fourth_tumor_track: dna_found` and `fourth_tumor_data: dna_in_vitro`, or `fourth_tumor_result: rna_supports_unrelated` with `fourth_tumor_data: rna_in_vivo` and `results/rna_fourth_power.tsv` present. At least four groups are established as pairwise unrelated. Scope `four_groups`.
5. **`undecidable`** in every other case: `abc_result` is `partial` or `not_run`; or `abc_result` is `confirmed` but the fourth tumor is `dna_gray`, `rna_consistent_unrelated`, `rna_inconclusive`, `not_assessed`, or `rna_supports_unrelated` without meeting every condition above; or data are missing. Scope `abc_only` if `abc_result` is `confirmed` (A/B/C are settled as three unrelated tumors, the fourth is not established); `none` if `abc_result` is `not_run`; otherwise `four_groups` if the fourth tumor was assessed, else `abc_only`.

Meaning of the values:

- `true`: the data confirm at least four unrelated tumors among the public samples tested.
- `false`: the data reject "at least four unrelated tumors" among the public samples tested.
- `undecidable`: the data neither confirm nor reject it. This includes the case where A, B and C are settled as three unrelated tumors on DNA but the fourth tumor is not established. That A/B/C result is kept in `abc_result: confirmed`.

`false` in step 3 does not depend on `abc_result`, because A, B and C together hold at most three founding tumors.

## 5. Verdict file

`results/verdict.json`, written by the run:

```json
{
  "core_claim": "true | false | undecidable",
  "core_claim_scope": "four_groups | abc_only | none",
  "rationale": "one short sentence",
  "abc_result": "confirmed | refuted | partial | not_run",
  "groups_tested_on_pure_dna": ["A", "B", "C"],
  "fourth_tumor_track": "dna_found | rna_fallback",
  "fourth_tumor_data": "dna_in_vitro | rna_in_vivo | none",
  "fourth_tumor_result": "dna_unrelated | dna_related | dna_mislabeled_known_line | dna_fails_clonality | dna_gray | rna_supports_unrelated | rna_consistent_unrelated | rna_subline_signal | rna_mislabeled_known_line | rna_inconclusive | not_assessed",
  "historical_subclaim": "consistent | inconsistent | refuted | not_assessed",
  "positive_control_passed": true,
  "evidence": ["results/pairwise_snv_matrix.tsv"]
}
```

`core_claim` holds only the ternary. The old multi-label values (`confirmed`, `refuted`, `partially_refuted`, `confirmed_abc_dna`, `refuted_abc_dna`, `partially_refuted_abc_dna`, `partial`) are not allowed there; their meaning is carried by `abc_result` and `fourth_tumor_result`.

Consistency rules checked by `scripts/verify290.py`: `core_claim` is one of `true`, `false`, `undecidable`; `core_claim` equals the value produced by the section 4.7 steps from `positive_control_passed`, `abc_result` and `fourth_tumor_result`; `core_claim_scope` equals the scope from those steps; `rationale` is a non-empty string; `true` requires `core_claim_scope: four_groups` and an established fourth tumor; `false` and `true` require `positive_control_passed: true`; `abc_result: confirmed` with a fourth tumor that is not established gives `undecidable` with `core_claim_scope: abc_only`; `dna_*` fourth-tumor results require `fourth_tumor_track: dna_found`, and `rna_*` results require `rna_fallback`; `rna_fallback` requires `results/rna_fourth_power.tsv`.

## 6. Compute constraints (keep wall-clock near 2–4 h)

1. Prefer ENA direct FASTQ URLs over `fasterq-dump`. Verify MD5s.
2. Restrict `bcftools mpileup` to a GENCODE CDS/exome BED plus chrM and chrY. Calling all ~2.7 Gb of GRCm39 adds hours with no gain for WES or RNA.
3. Prefer WES, and cap any WGS run, so one 30–80 GB WGS run cannot stall the pipeline.
4. On `rna_fallback`, download at most two tumor RNA runs (about 3–4 GB each) and optionally one blood RNA run (about 6–7 GB).

Estimated on December 21, 2026: about 2–4 h on 8–16 cores, 1.5 h best case, 5–8 h if SRA throttles or a group only has large WGS runs. Planned footprint about 15–25 GB of reads if WES-first, plus reference and index, plus up to about 14 GB on the RNA track.

## 7. Deliverable shape

The primary deliverable is `results/verdict.json` with `core_claim` = `true`, `false` or `undecidable`, `core_claim_scope` and a one-sentence `rationale`, produced by the section 4.7 mapping. Under it sit the evidence: one heatmap of shared unfiltered clonal SNVs and one germline/chrM/sex table, where cross-group DNA values are either hundreds to thousands or about 0, plus the audit notes and the RNA power table when the fallback track ran. The report states the ternary verdict first, then `abc_result`, the fourth-tumor track and result, and the historical sub-claim, each separately.
