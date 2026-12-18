# A spermidine–malate chain at the C terminus of YgiB

Status: Partial result · Domain: Biology · Source: [Genome Gazing Conjecture 163](https://conjectures.claude.com/genome-gazing/163)

**[Full report (REPORT.md)](./REPORT.md)**

## Key Contributions

- **Identification of malate as the leading candidate for the unknown diacid.** The conjecture proposes alternating spermidines and unidentified diacids. We determined that malic acid combined with spermidine predicts a repeat mass of 243.158292 Da and a complete modification of 1,099.780499 Da, matching the observations. This transforms an unidentified modification into a specific, experimentally testable chemical hypothesis.
- **Fragmentation evidence distinguishing competing chemical structures.** Previously unexplored 14-SPD spectra revealed cleavages *within* the repeating unit, favoring spermidine–malate over the mass-identical hydroxyspermidine–succinate alternative. None of 20,000 alternative internal mass partitions matched the observed diagnostic fragments as well. This substantially strengthens the proposed chemical identity beyond what precursor mass alone establishes.
- **Independent reconstruction of the modification at the terminal glycine.** Two complementary fragment pairs independently reconstructed the modification as 1,099.780604 and 1,099.780924 Da, with one pair isolating the final glycine. Although the conjecture already suggested terminal localization, these measurements provide unusually precise additional evidence that the modification resides on the predicted attachment site.
- **Evidence for a previously unreported two-repeat modification.** A candidate +613.463916 Da modification was detected across three acquisition methods, extending the proposed three- and four-repeat series. If confirmed as a biological intermediate rather than a fragmentation artifact, it would support a stepwise polymerization mechanism and help explain how chain length is established.
- **Evidence that the proposed recognition motif may be broader than originally suggested.** Among 191 neighboring DUF1190 proteins lacking the exact `GG[FYW]G` motif, terminal glycine or serine remained strongly enriched at 84%. This suggests that terminal residue identity may be an important recognition feature even without the canonical motif, potentially expanding the predicted substrate family.
- **Overall significance:** The strongest novel contribution is the chemical identification hypothesis and its supporting fragmentation evidence. The conjecture now has a substantially more specific proposed molecular mechanism, although direct YgiC catalysis and definitive malate identification remain unproven.

*These findings are novel relative to the published conjecture and literature examined; absolute scientific priority has not been established.*

## Quick Verification (Offline)

From this folder, with Python 3.12, NumPy, requests, and lxml:

```bash
python audit163.py
python top163.py results/11.top.json results/21.top.json
python chain163.py ec14 kp14 se14 ferg14 ec38 kp38 se38 ferg38
python families163.py --offline
```

These commands use `results/` and `conjecture-163-artifacts.zip`. They do not download the FAIMS `.raw` files or the tryptic mzML files. `chain163.py` rewrites `results/chain.csv`.

## Contents

| Path | Role |
| --- | --- |
| [REPORT.md](./REPORT.md) | Full technical write-up |
| `*163.py` | Analysis and verification scripts |
| `results/` | Centroided spectra, product-ion matches, chain assignments, and family tables |
| `conjecture-163-artifacts.zip` | Thirteen data files read by `audit163.py`, `fetch163.py`, and `bottom163.py` |
