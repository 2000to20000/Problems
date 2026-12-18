# Contributor and agent rules

This repository records open problems and the evidence toward them, mainly in biology and spectroscopy, sometimes in mathematics. The root `README.md` is the index. Solved is for a closed question. Partial Results is for everything still open.

## Folder contract

Put each problem at `problems/<domain>/<stable-slug>/`. One folder per question. Do not open a second folder for the same target.

A complete folder is self-contained:

- `README.md` — short landing page: status, source, key contributions, quick verification commands, and contents. Link the full write-up and the reproduction note from here.
- `REPORT.md` — the full technical write-up. State what the data establish and what is still open. Keep the open part visible.
- A reproduction note (`REPRODUCE.md`, or the name the packet already uses) that says how to rerun the calculations from the files in the folder and from the public archives they cite.
- The scripts and derived tables the write-up links, at those paths. Do not add an empty `scripts/` or `data/` directory when the packet already has its own layout.

When you add or revise a problem, update its row in the root `README.md` in the same commit.

## Evidence

Check every quantitative claim against the raw data or the calculation that produced it. If a number is not in a committed table, a script output, or a cited public record, do not write it.

Do not fabricate measurements, spectra, identifications, intensities, retention times, mass errors, or search counts. Do not fill a missing table with plausible values. If a file is absent, say so.

Do not overclaim occupancy. An intensity ratio is not a fraction of molecules modified unless a calibration shows that. Report the measurement.

Do not overclaim causality. A neighboring gene, a detected peptide, and a mass shift do not show that an enzyme made the modification, or that it formed in a living cell rather than in the medium or during handling. Leave that question open until an experiment or a calculation closes it.

A targeted reanalysis of one public dataset is not an independent biological replicate. Repeated scans from one run are not replicates. Say which is which.

## Files that stay out of git

Never commit raw mass-spectrometry or identification files. That includes `.raw`, `.mzML`, `.mzML.gz`, `.mgf`, `.mgf.gz`, `.mzid`, and `.mzid.gz`. These are often hundreds of megabytes. Cite the public accession (PRIDE, MassIVE, or the equivalent) and record checksums in `REPRODUCE.md` when you have them.

Do not commit Python caches (`__pycache__/`, `*.pyc`, `.venv/`), `.DS_Store`, or temporary outputs. `.gitignore` already excludes them.

Derived tables that the write-up depends on belong in `data/` when they are small enough to commit. If a derived file is too large, record its location and checksum in `REPRODUCE.md` instead of committing it.

## Status

- **Partial result.** The question is still open. The folder states what the evidence supports and what it does not.
- **Solved.** The stated question is closed, the folder contains the evidence, and `REPRODUCE.md` is enough for someone else to check it. Move the index row from Partial Results to Solved in the same commit.

## Writing

Use plain sentences. Keep peptide sequences, accessions, tolerances, and measured numbers as they were obtained. Link the public dataset and the protein or genome record. Use relative links for tables and scripts inside the problem folder.
