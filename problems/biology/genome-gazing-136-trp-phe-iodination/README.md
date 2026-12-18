# Site-specific iodination of tryptophan and phenylalanine in bacterial proteins

Status: Partial result · Domain: Biology · Source: [Genome Gazing Conjecture 136](https://conjectures.claude.com/genome-gazing/136)

**[Full report (REPORT.md)](./REPORT.md)** · **[Reproduction guide (REPRODUCE-136.md)](./REPRODUCE-136.md)**

## Key Contributions

- **Identification of a specific candidate iodinating enzyme.** The only annotated vanadium-dependent haloperoxidase (VHPO) in *C. baltica* strain 18 is located just two genes from the iodinated SusD protein. This association is conserved across all six examined genomes carrying the exact target peptide, and the enzyme was detected in all six culture experiments. This provides a concrete, experimentally testable mechanism for biological iodination.
- **Strong evidence against iodoacetamide as a universal explanation.** Analysis of the 274,231 culture spectra found overwhelming evidence that these samples were not routinely treated with iodoacetamide, unlike the seawater samples. This substantially weakens one of the original conjecture's principal artifact explanations, although other sources of accidental iodination remain possible.
- **Identification of a conserved potential iodination locus.** Two additional proteins belonging to the conjecture's proposed PF07593 enzyme family were found adjacent to the VHPO gene, despite being annotated as unrelated repeat proteins. Both were detected experimentally. This raises the possibility that multiple neighboring proteins participate in iodination, rather than the two proposed enzyme families representing mutually exclusive explanations.
- **A structural explanation for residue selectivity.** Structural modeling revealed that W91 and unmodified W97 both approach the predicted sugar-binding pocket, but W91 has approximately eleven times greater solvent-accessible ring area. This provides a plausible explanation for selective iodination while also demonstrating that residue specificity alone cannot establish enzymatic targeting.
- **Independent identification of iodination without assuming its chemistry.** Searches permitting arbitrary mass modifications across millions of candidate residue placements independently ranked the proposed tryptophan and phenylalanine peptides first, recovering the mass expected for iodine substitution. This substantially strengthens the chemical assignments by reducing the possibility that the original findings resulted from searching specifically for iodine.
- **Evidence for a previously uncharacterized nickel-associated peptide species.** A recurring unexplained mass-spectral cluster contains fragments consistent with nickel binding to the iodinated SusD peptide, including characteristic nickel isotope spacing. This remains exploratory but identifies an additional chemical phenomenon that may help explain the spectroscopy of the modified protein.
- **Overall significance:** The most consequential discovery is the conserved, expressed VHPO-associated gene neighborhood. It advances the conjecture from an unusual mass-spectrometry observation toward a specific biological mechanism that can be experimentally tested.

## Quick Verification (Offline)

From this folder, with Python 3.12 and pandas:

```bash
python verify136.py
```

That command checks the formula list, the nine Pfam HMM checksums, the retained result tables, and the relative links in `REPORT.md` and `REPRODUCE-136.md`. It also checksums the public downloads named in `public136/`. Those files are not in this repository, so that step stops until they are fetched. `archive136.py` additionally requires `conjecture-136-artifacts.zip`, which is not in this packet.

## Contents

| Path | Role |
| --- | --- |
| [REPORT.md](./REPORT.md) | Full technical write-up |
| [REPRODUCE-136.md](./REPRODUCE-136.md) | How to rerun the analyses |
| `*136.py` | Analysis and verification scripts |
| `results136/` | Derived tables |
| `public136/` | Download manifests and Pfam HMM profiles |
| `audit_inputs/verify-136/` | Tables, sequences, structures, and hash targets the scripts and report still use |
