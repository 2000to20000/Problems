# Intended placement in 2000to20000/Problems

Eventual path: `problems/biology/genome-gazing-290-mc38-unrelated-tumors/`

Follow the repo's `AGENTS.md` folder contract:

- `README.md`: short landing page (status, source, key contributions, quick verification, contents). Until the run finishes, status stays "Open" and the folder is not added to the root index.
- `REPORT.md`: full write-up. State what the data establish and what stays open, including the historical sub-claim.
- `REPRODUCE-290.md`: how to rerun from the committed files and the public accessions, with tool versions and checksums of downloaded references and reads.
- `scripts/verify290.py` and the analysis scripts the run produces, plus the small derived tables in `results/`.
- Keep raw reads (`.fastq`, `.fastq.gz`, `.sra`), alignments (`.bam`, `.cram`) and the reference genome out of git. Cite accessions and record checksums in `REPRODUCE-290.md`.
- Update the root `README.md` index row in the same commit. List it under Partial Results unless the core claim is closed and reproducible; only then move it to Solved. Closed means `results/verdict.json` has `core_claim` `true` or `false`; `undecidable` stays under Partial Results.

`APPROACH.md`, `HARNESS_PROMPT.md`, `samples.tsv.template` and `PROBLEMS_FOLDER.md` are planning files for the run. Drop them from the committed folder unless Jake wants the plan kept with the result.
