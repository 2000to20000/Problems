# Reproducing the computational contribution to Conjecture 136

Read the [research contribution](REPORT.md) first. To reproduce the principal analyses, use a clean directory with `conjecture-136-artifacts.zip`, the `*136.py` scripts and both Markdown documents named in `verify136.py`, or inspect `results136/` directly. The ZIP provides the targeted screens, extracted spectra, reference sequences and structural models. Its intermediate working notes are retained for provenance; use the linked contribution for final interpretations. The outputs are tab-delimited; one row can represent one hypothesis about a scan rather than one observation.

## Inputs and execution

Tested with 64-bit Python 3.12.8 on Windows. Allow several GB of disk space and memory. The scripts use the current directory, preferring a local `.analysis_deps` for extra packages. An isolated environment is recommended for a fresh run. From the workspace root:

```powershell
python -m pip install numpy==2.0.2 scipy==1.15.1 pandas==2.2.3 requests==2.32.3 biopython==1.89 pyhmmer==0.12.3 pyrodigal==3.7.1 tmtools==0.3.0
python -m zipfile -e conjecture-136-artifacts.zip audit_inputs
python fetch136.py genomes sea culture
python archive136.py
python adduct136.py
python structure136.py
python sea136.py
python challenge136.py
python steps136.py
python rescue136.py
python carrier136.py
python offcenter136.py
python orders136.py
python open136.py
python mixtures136.py
python domains136.py
python strains136.py
python culture136.py
python summarize136.py
python verify136.py
```

Stop on errors. `python fetch136.py resume` is an alternative for interrupted culture downloads. Never run both download modes simultaneously. The network steps retrieve deposit URLs or enumerate assembly directories, even if local data exist. To check the retained files offline, only the final verification command is needed. Avoid `--partial` for final results. Fresh downloads or rerunning the profiling scripts can replace manifests; preserve the supplied ones for comparison.

Sources with sizes and SHA-256: [culture](public136/culture.tsv), [seawater](public136/sea.tsv), [GenBank assemblies](public136/genomes.tsv), [RefSeq proteomes and annotations](public136/strains.tsv). [Pfam profiles](results136/profiles.tsv) record checksums of decompressed HMMs. The genome subset is intentional, not representative of all bacteria. The cited experiments' publications describe methods; a paper is not a per-sample reagent log.

## Analysis definitions

* **Targeted discovery:** The 13-protein panel covered 195 fully tryptic W peptides (6–40 amino acids, ≤1 missed cleavage). The extended panel included 310 fully tryptic and 6,693 semi-tryptic peptides with ≤2 missed cleavages. The original targeted screen considered 1+ and 2+ b/y ions within ±20 ppm; strict matches required ≥6 ions, ≥40% of possible positions and ±10 ppm precursor agreement. It also tested 30 aromatic/histidine controls, 15 cysteine controls and the m/z 284.9883 marker independently of sequence. See [screen totals](audit_inputs/verify-136/audit_summary_all6.tsv) and [scan-level marker results](audit_inputs/verify-136/immonium_all6.tsv). The targeted panel did not contain the W91 carrier. The full-proteome search below provides the scan-level test of that sequence.
* **Mass conventions:** [ions136.py](ions136.py) uses monoisotopic residue masses, H₂O for termini and proton mass for charge. `mz(seq)` in this helper returns *neutral* mass. The iodine substitution is +125.896646868 Da; deamidation +0.984015583; CAM +57.021464. Unless noted, the score counts singly charged b and y positions within ±15 ppm with no intensity weighting. It is not a probability. A shift-bearing precursor plus mostly unshifted fragments is insufficient to localize a residue. `site` is one-based in result files. Immonium peaks are separate evidence, not included in the b/y score.
* **Archive:** [archive136.py](archive136.py) compares ZIP members, checks supplied script/table hashes, recomputes strict flags on 443,440 data rows, elemental composition, isotope ratios and locations. The archived peak lists omit some low-level ions. [verify136.py](verify136.py) checks the bounded formula list independently by solving for H, the primary FASTA/GFF, retained downloads, agreement with freshly processed scans, and report links. `adduct136.py` tests post hoc metal-compatible fragments; the labels do not assert identity.
* **Culture:** [culture136.py](culture136.py) decodes the deposited mzML format, checks all six SHA-256 hashes against the original internal report, then scores the RefSeq tryptic proteome (7–32 residues, ≤1 missed cleavage, excluding K/R before P). Search: z=2–4, ±10 ppm neutral precursor mass, zero or one isotope correction. Options include native, all-C CAM, single M oxidation and single W/F monoiodination. SusD additionally includes N7 deamidation with/without iodine, both W iodinated, Cl, Br, I+CH₂ and I+HNCO. A passing match ties or beats all co-tested scores and has ≥7 ions and ≥40% of possible positions. Raw SusD candidates are kept even when failing; `pass_filter` distinguishes these. The ≥10 subset is stricter. Reversed controls preserve the final residue and are recorded before competition; they are not a calibrated FDR.
* **Other culture evidence:** `*_windows.tsv` tests theoretical masses *inside* isolation windows (2+/3+); these scans can have a different selected precursor. [summarize136.py](summarize136.py) de-duplicates by run/scan, tests y7 and y8 jointly, and counts sequences unique to one reference protein after I/L collapse. `*_trace.tsv` stores 2+ peaks with M+1, not integrated concentrations. `early.tsv` correlates two ±0.010 m/z trace maxima within ±0.28 min of the local peak. The mzML reader is specific to the deposited binary arrays; it is not a general vendor file reader.
* **Clio:** [sea136.py](sea136.py) predicts proteins with Pyrodigal in metagenome mode. The initial screen tests 6–38 residue W/F tryptic peptides with ≤1 missed cleavage, fixed CAM, ±5 ppm, no isotope correction, and terminal-preserving reversals. It scores all possible modification positions for retained candidates. A second pass at ±10 ppm with 0/1 isotope correction compares native, mono-I and a double shift at one position for targets with ≥7 matches and nonnegative localization margin. `sea_strong.tsv` is the ≥10-ion mono-I subset merged with diagnostics. `sea_counts.tsv` is unfiltered; `denominators.tsv` requires ≥9 peaks. The final scan token **and run** identify a scan.
* **Expanded searches:** [challenge136.py](challenge136.py) adds several iodine masses, oxidation/deamidation/native competitors for selected spectra, optional 2+ fragments when z≥3, and CAM/free cysteine controls. `steps136.py` looks for peak spacings within 0.0035 Da without using a sequence. `rescue136.py` tests single −CH₂ variants and six-frame translation, stop-delimited segments ≥40 aa, peptides 5–42 aa, ≤2 missed cuts including cleavage before P. `carrier136.py` tests F/W-containing peptides of the F carriers, with I/L collapsed. `offcenter136.py` explores remaining F-marker scans at z=2/3, ±2 m/z, with no digestion constraint on 5–32 residue peptides. This deliberately wide screen is hypothesis generation only.
* **Adversarial checks:** [orders136.py](orders136.py) treats the shifted residue as `*`, fixes the final residue, and sums score distributions over prefix compositions. It asserts that the count equals the exact multinomial coefficient. [open136.py](open136.py) pools the previously selected spectra at their median isotope-corrected neutral precursor mass. It permits a single arbitrary ±300 Da shift at every position of every eligible 6–38 residue tryptic peptide with ≤1 missed cleavage in the relevant database. [mixtures136.py](mixtures136.py) scores unmodified strain 18 peptides within ±1 m/z at charges 1–4, then subtracts shared matched peaks. These stress tests reuse the discovery spectra and do not constitute independent replication.
* **Genomes and structures:** [domains136.py](domains136.py) tests the available profiles in its manifest at Pfam gathering thresholds. Missing profiles are skipped, not negative results. [strains136.py](strains136.py) compares 14 specified assemblies using phmmer and global sequence alignments. Offsets are signed genomic CDS order, not transcription direction. [structure136.py](structure136.py) verifies model sequence, computes 960-point Shrake–Rupley accessibility and TM-align Cα fits and checks transformed RMSD. Ring atoms exclude backbone and Cβ. Distances are minimum distances to modeled sugar placement, not observations of a complex.

The scripts do not regenerate the PXD066074 and PXD005440 comparisons. Only numerical summaries of those searches are retained, and PXD053874 was assessed for sequence coverage only. The pipelines do not reproduce the site's custom scoring engine or Sage, a broad contaminant database, or an unbiased proteome-wide discovery analysis. Repeated scans, charge reassignments, related strains and related peptides should not be multiplied as independent trials.
