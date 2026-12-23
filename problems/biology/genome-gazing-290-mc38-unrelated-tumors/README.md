# Public samples of the mouse cancer line MC38 may derive from at least four unrelated tumors

Status: Open. Scaffold only; the analysis has not been run. · Domain: Biology · Source: [Genome Gazing Conjecture 290](https://conjectures.claude.com/genome-gazing/290)

**[Approach and decision rules (APPROACH.md)](./APPROACH.md)** · **[Harness handoff prompt (HARNESS_PROMPT.md)](./HARNESS_PROMPT.md)** · Full report (`REPORT.md`): not written yet.

## Claim

MC38 is usually traced to Colon 38, a dimethylhydrazine-induced mouse tumor reported in 1975. The conjecture says public samples labeled MC38 fall into four groups (tumors A, B and C, and a rare fourth tumor) that share almost no somatic mutations, and that the two largest groups differ in germline variants. On the conjecture page, each group has a different Kras or Trp53 mutation, only 1 of 666 marker mutations outside Kras and Trp53 is shared between groups, and groups A and B differ at 100 of 7,442 germline sites (1.3%), while two stocks of A differ at 0 of 12,221. The page itself notes that the groups could still be sublines of one tumor if variant filtering removed shared founding mutations.

Two claims are kept separate:

- **Core claim:** public MC38 samples derive from at least four unrelated tumors.
- **Historical sub-claim:** the rare fourth tumor is the original 1975 Colon 38. This can at most be shown consistent with dimethylhydrazine-induced colon cancer from public data, unless an archived 1975 stock is sequenced. It is not the target of the planned run.

## Approach

A DNA-first, four-stage gated pipeline on pure in vitro WES/WGS runs: lock samples from SRA/ENA metadata, fingerprint marker loci, call variants with one deterministic script and no recurrence filter, then build pairwise shared-mutation matrices over sites callable in both samples and audit them adversarially. Groups A, B and C are always settled on DNA. The fourth tumor is handled by a locked protocol: first look for a public DNA run whose markers match the fourth tumor; if none is found, test it on a small, bounded set of in vivo RNA-seq runs with a mandatory power calculation, and record A/B/C in a separate `abc_result` field. The run ends with one primary output: `true`, `false` or `undecidable` for the core claim ([APPROACH.md](./APPROACH.md) section 4.7). The harness needs no decision from Jake to start or finish. See [APPROACH.md](./APPROACH.md) section 2.2.

## Primary deliverable

`results/verdict.json`, with `core_claim` set to `true`, `false` or `undecidable` for the core claim ("public samples of the mouse cancer line MC38 may derive from at least four unrelated tumors"), plus `core_claim_scope` (`four_groups`, `abc_only` or `none`) and a one-sentence `rationale`. The A/B/C DNA result is kept in `abc_result`, the fourth-tumor result in `fourth_tumor_result`, and the historical sub-claim in `historical_subclaim`; none of them replaces the ternary. Settling A, B and C as three unrelated tumors without an established fourth tumor gives `undecidable` with scope `abc_only`. Done means this file exists, follows the mapping in [APPROACH.md](./APPROACH.md) section 4.7, and passes `scripts/verify290.py`. Not produced yet.

## Established vs open

- Established by this folder: nothing yet.
- Open: the core claim and the historical sub-claim. Also open is whether any public DNA run belongs to the fourth tumor; the run will search for one, but nothing here shows that one exists.
- Fourth-tumor data gap: both fourth-tumor BioProjects named on the page (`PRJNA698537`, `PRJNA1378553`) hold only RNA-seq runs, and the page describes them as in vivo studies (checked against ENA metadata on December 21, 2026; see [metadata/](./metadata/)). The locked fourth-tumor protocol closes this gap for the harness: A/B/C are settled on DNA regardless, and the fourth tumor is tested either on a DNA run found elsewhere or on the bounded RNA track, with its evidence labeled as RNA/in vivo.

## Quick verification (offline)

From this folder, with Python 3.9 or later and no third-party packages:

```bash
python3 scripts/verify290.py
```

Before the run this reports `NOT RUN` and exits 2. After the run it checks that the locked manifest, the four result matrices, the verdict file and `REPORT.md` exist, that the matrices are square, symmetric and cover the manifest, that `core_claim` is `true`, `false` or `undecidable`, and that it matches the mapping in APPROACH.md section 4.7 given the positive control, `abc_result` and `fourth_tumor_result`. It checks consistency only; it does not decide the conjecture.

## Contents

| Path | Role |
| --- | --- |
| [APPROACH.md](./APPROACH.md) | Stage gates, success criteria, evidence labels, true / false / undecidable mapping, compute constraints |
| [HARNESS_PROMPT.md](./HARNESS_PROMPT.md) | Self-contained prompt for the agentic harness run |
| [samples.tsv.template](./samples.tsv.template) | Column layout for the Stage 0 manifest `samples.tsv` |
| [metadata/](./metadata/) | ENA metadata snapshots of candidate DNA runs and of the two fourth-tumor BioProjects (no reads) |
| [scripts/verify290.py](./scripts/verify290.py) | Offline consistency checker |
| [results/](./results/) | Output tables from the run (empty until then) |
| [PROBLEMS_FOLDER.md](./PROBLEMS_FOLDER.md) | Intended path and layout in 2000to20000/Problems |
