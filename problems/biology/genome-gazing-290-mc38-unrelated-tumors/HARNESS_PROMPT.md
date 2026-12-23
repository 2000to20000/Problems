# Harness prompt: Genome Gazing #290 (MC38 unrelated tumors)

Paste everything below the line into the harness. It is self-contained; the files it names are in the working folder.

---

## Task

Test the core claim of Genome Gazing conjecture #290: "Public samples of the mouse cancer line MC38 may derive from at least four unrelated tumors" (https://conjectures.claude.com/genome-gazing/290).

Working folder: `/workspace/genome-gazing/290/`. Read `README.md` and `APPROACH.md` there first. `APPROACH.md` is the governing plan: stage gates, thresholds and output names. If this prompt and `APPROACH.md` differ, follow `APPROACH.md` and note the difference in `REPORT.md`.

Keep two claims separate:

- Core claim: public MC38 samples derive from at least four unrelated tumors (groups A, B, C and a rare fourth tumor).
- Historical sub-claim: the rare fourth tumor is the original 1975 Colon 38. Do not try to prove this. At most report whether the fourth group's markers and spectrum are consistent with it, or whether it is a mislabeled known line.

The conjecture is open. Do not describe it as settled unless the decision rules below give `true` or `false` on the data you produced. Run autonomously from start to finish. Do not stop to ask for a decision about the fourth tumor; follow the locked fourth-tumor protocol below.

## Background from the conjecture page

- Groups A, B, C and the fourth tumor each have a different Kras or Trp53 mutation. SHP2 G503V is in A; KRAS G13R is in C. The fourth tumor carries Apc nonsense mutations.
- Only 1 of 666 markers outside Kras and Trp53 is shared between groups. Groups A and B differ at 100 of 7,442 germline sites (1.3%); two stocks of A differ at 0 of 12,221.
- The page's main limitation: the groups could still be sublines of one tumor if variant filtering removed shared founding mutations. The page discarded variants that occurred in normal cells or repeatedly in unrelated lines. Your re-call must not use any recurrence filter.
- Two lines described as sarcomas shared 391 mutations with group C, and another line carried some of B's markers.
- Fourth-tumor BioProjects: `PRJNA698537` and `PRJNA1378553`, described on the page as in vivo studies.
- Reference: GRCm39 (GCF_000001635.27) and GENCODE mouse annotation.

## Known data constraint (metadata checked December 21, 2026)

- `PRJNA698537`: 9 runs, all RNA-Seq tumor samples. NTC controls: `SRR13594944`, `SRR13594945`, `SRR13594946`.
- `PRJNA1378553`: 69 runs, all RNA-Seq; 35 tumor and 34 blood samples. Vehicle tumor runs: `SRR36390739`–`SRR36390743`. Vehicle blood runs: `SRR36390773`–`SRR36390777`.
- Neither project has WES/WGS, and neither is in vitro. See `metadata/ena_4th_tumor_bioprojects_runs.tsv`.
- `metadata/ena_mc38_dna_candidates.tsv` lists 68 public genomic DNA runs (WXS, WGS, WGA, targeted capture) whose ENA metadata mention MC38 or that come from related syngeneic-model studies, with ENA FASTQ URLs and MD5s. It is a candidate list only. Group membership, in vitro status and whether a run is really MC38 are not established; some rows are controls (for example C57BL/6 DNA, B16F10, CT26, MCA205) or implanted tumor tissue. Do not assume any of them is the fourth tumor.

## Locked fourth-tumor protocol

**Primary path (DNA-first, always run):**

1. Lock and settle groups A, B and C, the positive control and the negative controls on pure in vitro DNA only. This settles unrelated-tumor status among A, B and C, recorded as `abc_result`.
2. In Stage 0/1, actively look for any public DNA run whose Stage 1 fingerprint matches the fourth tumor: Apc nonsense mutation(s) and markers consistent with an intestinal, dimethylhydrazine-type tumor, and not matching the A/B/C drivers (no SHP2 G503V as in A; KRAS G13R not the primary assignment, as in C; Kras/Trp53 distinct from A, B and C). Search beyond the two named BioProjects: DNA runs of Cellosaurus MC38 stocks (CVCL_B288), studies citing Colon 38 or dimethylhydrazine, any DNA deposited with the expression-array match GSE203597, and any candidate in `metadata/ena_mc38_dna_candidates.tsv` whose markers fall outside A, B and C. Log each search and its result in `results/gates.md`.
3. If a DNA fourth-tumor candidate is found and passes Gate 1, or is flagged at Stage 1 for failing the `Apc` nonsense check on partial/streamed reads, carry it into Stage 2 for full download and full-depth alignment before making any track decision (asymmetric cost: dropping on partial reads loses the only DNA path to a `true` verdict, while flagging costs bounded compute). Only after the full-depth call can it be dropped; if confirmed at full depth, keep it in the DNA matrix, judge the fourth tumor on DNA, and set `fourth_tumor_track: dna_found`, otherwise drop it and switch to `rna_fallback`.

**Fallback path (always defined; run if no DNA fourth-tumor run is found):** set `fourth_tumor_track: rna_fallback`.

4. Do not leave the fourth tumor silently untested. Run the bounded RNA secondary track:
   - Lock 1–2 high-depth NTC tumor RNA runs from `PRJNA698537` (prefer `SRR13594944`, `SRR13594945`, `SRR13594946`), or a vehicle tumor run from `PRJNA1378553`. Do not use drug-treated or knockdown runs as the primary fourth-tumor sample.
   - Optionally use one matched vehicle blood RNA run from `PRJNA1378553` only as the host germline reference for that animal, never as tumor somatic data. Label it `group_label=control`.
   - Cap RNA downloads: prefer one run of about 3–4 GB. Do not download all 69 runs of `PRJNA1378553`.
   - Align RNA with a splice-aware aligner (`STAR` two-pass or `HISAT2`) and split `N` CIGAR reads before pileup. Call coding SNVs only (GENCODE CDS BED), with no recurrence filter. Compare pairwise with A/B/C DNA at sites with DNA depth ≥ 20x and RNA depth ≥ 10x. Count a shared site when the same alternate allele is present in RNA at VAF ≥ 0.10; do not apply the DNA VAF ≥ 0.25 clonality rule to RNA.
   - Exclude likely RNA-editing sites (A>G changes absent from all DNA samples, annotated editing sites) and host germline sites that are alternate in the blood reference. Report the excluded counts.
   - Check that the RNA runs' markers match the fourth tumor. If they match A, B or C instead, record `fourth_tumor_result: rna_inconclusive` with the reason.
   - RNA comparisons never support germline conclusions.
5. Stage 3 must run the RNA power calculation in `APPROACH.md` section 4.5 and write `results/rna_fourth_power.tsv`.

Record the track in `results/gates.md` and in the fourth-tumor rows' `notes` in `samples.tsv` (`fourth_tumor_track=dna_found` or `fourth_tumor_track=rna_fallback`).

## Pipeline

Run the four stages in order. Do not start a stage until the previous gate passes. Log each gate result in `results/gates.md`.

### Stage 0: sample lock (metadata only)

- Query SRA/ENA metadata for MC38 WES/WGS runs, the fourth-tumor BioProjects, the DNA sources in the fourth-tumor protocol, and controls B16F10, MCA205, CMT93, CT26. Start from the files in `metadata/`.
- Lock 10–12 pure in vitro DNA runs in `samples.tsv` (copy the header from `samples.tsv.template`): two stocks each of A, B and C where available, any DNA run fingerprinted as the fourth tumor, and controls. Prefer WES. Include CMT93 and CT26 DNA when public in vitro DNA exists, for the fourth-tumor line-swap check.
- Reject in vivo and graft samples from the DNA analysis. The only exception is the RNA secondary track, whose rows have `assay=RNA`, `in_vitro=no` and `fourth_tumor_track=rna_fallback` in `notes`.
- Columns: `run_accession`, `bioproject`, `group_label` (A, B, C, 4th, control, positive_control), `assay` (WES, WGS, RNA), `in_vitro` (yes, no, unknown), `notes`. Put the evidence for each group label in `notes`.
- Gate 0 passes when pure in vitro DNA runs are locked for A, B and C, the negative controls and the positive control (two independent stocks of one group, ideally A), and each DNA row has a label with recorded evidence. Gate 0 passes whether or not the fourth tumor has DNA; record `fourth_tumor_track: dna_found` or `fourth_tumor_track: rna_fallback`. Gate 0 does not stop for a missing fourth-tumor DNA run.

### Stage 1: fast fingerprint

- Check `Kras`, `Trp53`, SHP2 (`Ptpn11`) G503V, `Apc`, chrM, chrY, `Nnt` and `Crb1` rd8 on each locked run before full downloads.
- Use streamed or partial data. Do not download full WGS runs for this step.
- Use the same marker check on unassigned DNA candidates to look for a fourth-tumor DNA run, and on the RNA runs to confirm they match the fourth tumor.
- Gate 1: each run matches its assigned group's markers and looks like clean cell-line material (DNA rows). Reassign or drop A, B, C and control failures and record why. Do not drop a fourth-tumor DNA candidate that fails the `Apc` nonsense marker check on partial/streamed reads: log it in `results/gates.md` as a Stage 1 flag and proceed to a full download and full alignment of that candidate in Stage 2 before any track decision is made (asymmetric cost: dropping loses the only DNA path to a `true` verdict, while flagging costs bounded compute). Only after the full-depth Stage 2 call can a fourth-tumor DNA candidate be dropped and the track switched to `rna_fallback`.

### Stage 2: variant calling and matrices

- One deterministic script: `minimap2` or `bwa-mem2`, then `bcftools mpileup`/`call`, against GRCm39, with Mouse Genomes Project variants for standard germline masking. RNA rows follow the RNA rules above.
- Pairwise DNA comparisons only at common callable sites (depth ≥ 20x in both). Clonal = VAF ≥ 0.25.
- No recurrence filter.
- Write to `results/`: `pairwise_snv_matrix.tsv`, `pairwise_callable_sites.tsv`, `pairwise_indel_matrix.tsv`, `germline_substrain.tsv`, `sbs96_signatures.tsv`, and `results/verdict.json` in the format in `APPROACH.md` section 5. Matrices cover every run in `samples.tsv`.

### Stage 3: adversarial audit and write-up

- Recompute pairwise overlaps with zero filters at common ≥ 20x sites.
- Mandatory on `rna_fallback`: compute how many shared coding SNVs would be expected if the RNA fourth-tumor sample were a subline of each DNA group, and how many if it were unrelated; compare with observed. Write `results/rna_fourth_power.tsv`. Check RNA-editing exclusions and host reads.
- Check whether any group matches a known non-MC38 syngeneic line. The fourth tumor vs CMT93/CT26 check is mandatory when those controls are in the manifest, on either track.
- Check that no germline split comes from host-stroma DNA.
- Run `python3 scripts/verify290.py`.
- Write `REPORT.md` (what the data establish, what stays open, every number traceable to a file in `results/`) and `REPRODUCE-290.md` (commands, tool versions, accessions, checksums).

## Decision rules

The primary output is `core_claim` = `true`, `false` or `undecidable` for the core claim only. `APPROACH.md` section 4 defines the evidence labels; section 4.7 defines the mapping. Summary:

Evidence labels (common callable sites, no recurrence filter):

- Positive control first: two stocks of one group should share 500–2,000+ clonal SNVs, dozens of identical somatic indels, < 0.05% discordant germline sites, and identical chrM and sex. If it fails, `positive_control_passed: false` and `core_claim: undecidable`.
- DNA pair `unrelated`: shared unfiltered clonal SNVs ≤ max(10, 2 × observed negative-control overlap) with Jaccard < 0.01, 0 shared exact non-homopolymer somatic indels, and either a germline/chrM/substrain/sex split in pure in vitro DNA or ≥ 500 callable clonal somatic SNVs in both samples at common ≥ 20x sites. DNA pair `trunk`: ≥ 50 shared identical non-hotspot clonal SNVs (or ≥ 25 corroborated by ≥ 2 shared exact non-homopolymer somatic indels and no germline split). DNA pair `gray`: anything else.
- `abc_result` (A/B/C on pure in vitro DNA): `confirmed` if all three cross-group pairs are `unrelated`; `refuted` if any pair is `trunk`; `partial` if no trunk but some pair is `gray`; `not_run` if not assessed or the positive control failed.
- Fourth tumor on DNA (`dna_found`): `dna_unrelated`, `dna_related` (trunk with A, B or C), `dna_mislabeled_known_line` (matches CMT93, CT26 or another known line), `dna_fails_clonality`, `dna_gray`, `not_assessed`.
- Fourth tumor on RNA (`rna_fallback`): `APPROACH.md` section 4.5 labels unchanged (`rna_supports_unrelated` only if every condition there is met, `rna_subline_signal`, `rna_consistent_unrelated`, `rna_inconclusive`), plus `rna_mislabeled_known_line` if it matches CMT93 or CT26.

Mapping, applied in order; the first match sets `core_claim`:

1. `undecidable` if the positive control failed. Scope `none`.
2. `false` if `abc_result: refuted` (A/B/C hold at most two founding tumors, so at most three unrelated tumors in total).
3. `false` if the fourth tumor is `dna_related`, `rna_subline_signal`, `dna_mislabeled_known_line`, `rna_mislabeled_known_line` or `dna_fails_clonality` (the fourth group adds no fourth unrelated tumor).
4. `true` if `abc_result: confirmed` and the fourth tumor is established as unrelated: `dna_unrelated` on pure in vitro DNA, or `rna_supports_unrelated` meeting every section 4.5 condition with `results/rna_fourth_power.tsv` present. Scope `four_groups`.
5. `undecidable` otherwise, including gray-zone matrices, missing data, and `abc_result: confirmed` with the fourth tumor `dna_gray`, `rna_consistent_unrelated`, `rna_inconclusive` or `not_assessed`. Three unrelated tumors among A/B/C alone is not `true` for the ≥ 4 claim; record it as `abc_result: confirmed` with scope `abc_only`.

`false` means the data reject "at least four unrelated tumors" among the public samples tested. Do not force `true` or `false` on a gray zone. A missing fourth-tumor DNA run is not by itself undecidable; it moves the fourth tumor to the RNA track.

Set `core_claim_scope` as `APPROACH.md` section 4.7 says, and write `rationale` as one short sentence.

Historical sub-claim: `consistent`, `inconsistent`, `refuted` or `not_assessed`, from the SBS96 C>T-rich spectrum, Apc nonsense mutations and intestinal expression markers. Never "proven". It is never an input to `core_claim`.

## Verdict file

Write `results/verdict.json` exactly in the format of `APPROACH.md` section 5: `core_claim`, `core_claim_scope`, `rationale`, `abc_result`, `groups_tested_on_pure_dna`, `fourth_tumor_track`, `fourth_tumor_data`, `fourth_tumor_result`, `historical_subclaim`, `positive_control_passed`, `evidence`. `core_claim` must be `true`, `false` or `undecidable`; do not put labels such as `confirmed_abc_dna` there.

## Compute constraints

1. Prefer ENA direct FASTQ URLs over `fasterq-dump`; check MD5s.
2. Restrict `bcftools mpileup` to a GENCODE CDS/exome BED plus chrM and chrY.
3. Prefer WES; cap or avoid large WGS runs.
4. On `rna_fallback`, download at most two tumor RNA runs and optionally one blood RNA run.

Target wall-clock is about 2–4 h. Keep downloads, alignments and intermediate files under `/workspace/genome-gazing/290/work/` and out of any git commit.

## Rules

- Do not invent samples, accessions, group assignments or numbers. If something is missing, say it is missing. Do not report a DNA fourth-tumor run unless Stage 1 markers show it.
- Every number in `REPORT.md` must come from a file in `results/` or a cited public record.
- Do not change the decision rules or thresholds. If they do not fit the data, report that instead.
- Do not push, open pull requests, or upload anything to GitHub or elsewhere. Leave the finished folder for Jake to review.
- Do not touch files outside `/workspace/genome-gazing/290/`.

## Done when

- `samples.tsv` is locked, `results/gates.md` records each gate and `fourth_tumor_track`.
- The four matrices and `results/verdict.json` exist, plus `results/rna_fourth_power.tsv` on `rna_fallback`.
- `python3 scripts/verify290.py` passes.
- `results/verdict.json` has `core_claim` = `true`, `false` or `undecidable`, with `core_claim_scope` and `rationale`.
- `REPORT.md` and `REPRODUCE-290.md` are written. `REPORT.md` states the ternary core-claim verdict first, then `abc_result`, the fourth-tumor track and result, and the historical sub-claim status, each separately.
