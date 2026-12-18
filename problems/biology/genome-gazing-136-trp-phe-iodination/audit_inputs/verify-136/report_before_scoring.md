# Verification of genome-gazing #136 (bacterial Trp/Phe iodination): status report

Written Dec 17, 2026, 2:45 PM ET, after the parent agent asked me to stop. **No MS2 spectrum has been scored yet, so #136 is neither verified nor falsified by this pass.** No PSM counts, precursor errors or fragment evidence are reported below, because none were measured.

## What was downloaded (about 434 MB total)
| File | Size | Status |
|---|---|---|
| `data/Biodiversity_C_Baltica_T240_R1_C_27Jan16_Arwen_15-07-13.mzML.gz` (PXD010000, *C. baltica* 18, control replicate 1) | 196,977,048 B | complete, gzip OK |
| `data/Biodiversity_C_Baltica_T240_R1_Inf_27Jan16_Arwen_15-07-13.mzML.gz` (PXD010000, phage-infected replicate 1) | 226,531,082 B | complete, gzip OK |
| `data/Biodiversity_C_Baltica_T240_R1_C_27Jan16_Arwen_15-07-13_msgfplus.mzid.gz` | 10,511,171 B | complete |

- **The MGF peak files are gone.** The six `*.pride.mgf.gz` files (260–316 MB) that the PRIDE API lists for PXD010000 return HTTP 404, and so do the mzML files under `generated/`. The mzML.gz files in the dataset root directory do download, and they are smaller than the API size suggested (197 MB and 227 MB compressed).
- **Spectrum counts** (from the mzML XML):
  - R1_C: 51,559 spectra, of which 43,803 are MS2.
  - R1_Inf: 54,747 spectra, of which 46,519 are MS2.
  - Instrument: Q Exactive, converted with ProteoWizard 3.0.9490.
- **PXD053874** (*C. lytica*, acrylamide-alkylated) has only Thermo `.raw` files (635–826 MB each) and no mzML or MGF. It was not downloaded. `fisher_py` was installed in `.venv`, but it cannot run because the box has no .NET or mono runtime.

## Target peptide
- The #136 page does not name the SusD protein, the peptide or the residue position. Its figures (`fig/*.svg`) give only counts: 28 spectra for "one SusD tryptophan" and 1,552 other tryptophans.
- The page does say the culture data came from PXD010000 (six cultures, three phage-infected) and PXD005440. So PXD010000 is the right dataset.
- *C. baltica* 18 has 13 SusD/RagB-family proteins in the deposited search. Their sequences were recovered from UniParc, because the UniProtKB entries are deleted, and saved in `seq/*.fa`.
- `susd_peptides.py` enumerated 195 Trp-containing tryptic peptides (0–1 missed cleavages, 6–40 residues) with unmodified and +I masses, in `susd_trp_peptides.tsv`. Examples:
  - A0A0A7K7A9 GWYGLYGDLDTTTDER (pos. 328): 1860.8166 Da unmodified, 1986.7133 Da +I.
  - A0A0A7K7A9 WGDDGLDQLTTTTNWDENNK (pos. 97, 2 W): 2322.0036 Da unmodified, 2447.9003 Da +I.
  - A0A0A7K2C4 ITEMQAGTDFTQQENYQVWR (pos. 106): 2444.1067 Da unmodified, 2570.0033 Da +I.
- These are candidate peptides, not the confirmed #136 site.
- In the deposited MS-GF+ mzTabs (which searched only oxidation on M), all of these SusD Trp peptides were identified in **unmodified** form. For example, GWYGLYGDLDTTTDER and WGDDGLDQLTTTTNWDENNK appear unmodified in several runs. This does not rule out iodination, because iodinated forms could not be identified by that search. It does mean the unmodified peptide is detectable in these runs, which matters for the "never detected unmodified" claim.
- The deposited mzid for R1_C confirms that only Oxidation (M) was searched as a variable modification.

## Why the spectra were not searched
- `mzml_inspect.py` (pyteomics, with psims installed in `.venv`) produced no output and no error. One run was aborted, and a rerun hit a 200 s timeout. The cause was not diagnosed.
- The next step is to parse the mzML with lxml iterparse, which is already installed system-wide, instead of pyteomics. Then run the precursor and b/y-ion scoring exactly as planned: ±15 ppm precursor; unmodified, +125.8966, +251.7933, +I+CH2 and +I+HNCO forms; iodotryptophan immonium ion at about 284.99.

## Verdict
- **No directional change from the spectral data:** none was analyzed.
- From the first pass, the *Cellulophaga* cultures show no evidence of iodoacetamide use.
- The deposited tables show the candidate SusD Trp peptides in unmodified form, but that search could not see iodinated forms.
- The decisive test, precursor and fragment evidence for +125.8966 Da on the SusD Trp in R1_C and R1_Inf, is still open.
