# Evidence for site-specific iodination of tryptophan and phenylalanine in bacterial proteins

Computational contribution to [Conjecture 136](https://conjectures.claude.com/genome-gazing/136) · 17 December 2026 · [Conjecture text and data references, version 3](https://conjectures.claude.com/data/c/136/v3/page.json)

## Summary

**The spectra strongly support site-specific iodination in bacterial protein samples. Whether living bacteria produced the modification remains open.** In six cultures of *Cellulophaga baltica* strain 18, we localized the modification to tryptophan 91 (W91) of the sugar-binding protein SusD, distinguishing it from W97 in the same peptide. In seawater, eight spectra from six depths support modification of the first phenylalanine in `GFVGNDNFLTTGR`. We could not establish a second phenylalanine site.

Three findings narrow the possible explanations. First, searches of the selected spectra allowing a single shift between −300 and +300 Da on any residue ranked both proposed peptide sequences first and recovered the mass expected for iodine replacing hydrogen. Second, the culture signal persists in samples with strong evidence against routine iodoacetamide treatment, making that reagent an unlikely explanation for **all** observations. Third, the gene encoding the modified SusD lies near a vanadium-dependent haloperoxidase gene, and peptides specific to that enzyme occur in all six cultures. Two nearby members of a second candidate protein family were also detected.

These results identify a specific protein, residue and candidate mechanism for experimental testing. They do not distinguish modification on a living cell from chemistry in the medium or during handling. A chemically favored site can look selective even without an enzyme that recognizes the protein.

## 1. Locating the modification in *Cellulophaga* SusD

We analyzed **274,231 tandem mass spectra** from three control and three phage-infected cultures in the [PXD010000 benchmark collection](https://www.ebi.ac.uk/pride/archive/projects/PXD010000) (Lee et al., 2022). Two complementary approaches proved important: searching predicted peptide sequences and looking directly for a fragment characteristic of iodinated tryptophan.

### From a diagnostic fragment to a unique protein

A panel of 195 tryptic peptides from 13 SusD/RagB proteins yielded 70 unmodified matches, 52 corroborated by deposited MS-GF+ identifications (Kim & Pevzner, 2014), but no convincing iodinated match. Expanding to 7,003 peptides, including semi-tryptic products, yielded 18 apparent iodine-containing matches. None had the diagnostic ion; all had competing identifications. The limiting factor was protein coverage: **the target protein was absent from the 13-protein panel**. RefSeq lists 28 SusD/RagB proteins in this strain. [Targeted screens and controls](audit_inputs/verify-136/audit_summary_all6.tsv)

Across all spectra, the iodotryptophan immonium ion at m/z 284.98832 appeared within ±15 ppm in 260 scans, reaching at least 5% of the strongest peak in 68 and at least 20% in 19. Three precursor masses recurred in all six runs: approximately 1387.444, 1388.427 and 1444.362 Da. Reading the fragment series of the first two identified `GTDWGDNGVWR`, a fully tryptic sequence found only once in the 3,921-protein [strain 18 reference](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000468615.2/). It spans residues 88–98 of [SusD WP_029444996.1](https://www.ncbi.nlm.nih.gov/protein/WP_029444996.1), locus `M666_RS02775`. [Marker scans](audit_inputs/verify-136/immonium_all6.tsv) · [Extracted peaks](audit_inputs/verify-136/identify284/target_peaks.tsv)

### Why W91 rather than W97?

The C-terminal fragment y7 contains W97. Extending it by one residue to y8 adds W91. In control scan R1_C 33367, that step is 1115.3539 − 803.3787 = **311.9752 Da**, compared with 311.97596 Da for tryptophan plus iodine minus hydrogen. The complementary N-terminal fragments independently give 586.0776 − 274.1030 = 311.9746 Da. W97 appears unmodified.

The complete proteome search recovered one primary and one additionally deamidated candidate in each run. Across these **12 precursor-matched spectra**, the y8−y7 step ranges from 311.9727 to 311.9779 Da and the marker reaches 55–79% of base intensity. In the second form, a further +0.984 Da beginning at y5 is consistent with deamidation of peptide residue N7. Its chromatographic apex follows the primary form by 1.30–1.45 minutes in every run. [Localization by scan](results136/archive_psms.tsv) · [Retention times and intensities](audit_inputs/verify-136/stoichiometry_all6.tsv)

Each of the 12 spectra matched 11–12 backbone ions in the full peak lists. Primary precursor errors were −1.17 to +0.19 ppm. The unmodified sequence reached at most three matches and the alternative W97 assignment five. No chlorinated, brominated or doubly iodinated SusD candidate passed. [Run summaries](results136/culture_summary.tsv)

**Reconciling the 28 spectra in Conjecture 136.** The instrument can fragment SusD while selecting another nearby precursor. Searching [isolation windows](results136/brackets.tsv) for the W91 step gives 39, **28**, 23 or 19 distinct scans at cutoffs of 8, 9, 10 or 11 backbone matches. All 28 at nine matches also contain the marker, and the 12 precursor-matched scans are a subset. This reconstructs the reported count under a plausible rule. Without the source scan list, it does not establish that the scans or rules were identical.

### Competing peptide assignments and specificity

We pooled the six primary spectra and allowed one arbitrary shift between −300 and +300 Da anywhere on an eligible strain 18 tryptic peptide. Among 604,895 placements, W91 ranked first with 69 summed b/y matches and an inferred shift of +125.89590 Da. The runner-up, with 64 matches, exposed a significant complication: **all six spectra contain a second peptide**. Unmodified `NLVDALVATEDAR` at m/z 693.86481, near SusD at 694.72940, explains 13–16 ions per scan. It also appears independently at charge 3 in R1_C scan 33407. Subtracting its peaks removes only the shared terminal arginine ion from the SusD assignment. The marker and both sides of the W91 step survive in every case. [Open search](results136/open.tsv) · [Peak subtraction](results136/mixtures.tsv)

The three control runs yielded 1,464 distinct unmodified W peptides after merging isoleucine/leucine, containing 1,538 W occurrences (1,553 including methionine-oxidized peptides). Overlapping peptides may count a residue twice, so these counts are not directly equivalent to the conjecture's 1,552. No other passing [W/F iodine candidate](results136/culture_I.tsv) had the corresponding marker. Of the two other ≥10-ion candidates, every match for `KALESFLGNVEGSLK` excludes F6. For `LFLGNIGKLWLNK`, a shift at G7 outscores W10, and nine of ten W10 matches are below 1% intensity.

## 2. Chemical identity, abundance and sample preparation

### Exact mass and isotopes

Replacing one hydrogen with iodine adds 125.896647 Da, giving neutral `C55H74N17O18I` at 1387.444245 Da. A bounded [formula search](audit_inputs/verify-136/check3_formula_candidates.json) found 20 possibilities within 2 ppm of the peptide mass. Iodine substitution fits both the precursor and the residue-specific fragments. A near-isobaric alternative containing bromine and three oxygens would produce a large M+2 peak that is not observed.

The predicted M+1, M+2 and M+3 intensities relative to M0 are 0.672, 0.260 and 0.073; [six-run apex means](audit_inputs/verify-136/check3_apex_envelopes.tsv) are 0.673, 0.222 and 0.078. The envelope is compatible with the assignment, although M+2 is lower than predicted. Naturally occurring iodine is effectively monoisotopic, so the envelope alone cannot identify it or establish where on the aromatic ring it sits.

### Abundant modified peptide, unknown fraction modified

The primary iodinated form reaches peak intensities of 5.15–9.15 × 10⁷ at 61.38–62.31 minutes. With an M+1 peak required, these maxima are 19–35 times the largest signal at the native mass in the exploratory 40–63 minute window. No confident native tandem spectrum emerged. The deposited MS-GF+ candidate in R3_Inf scan 42832 had only two matching ions and a q-value of 0.159.

A larger apparent native peak at 26–27 minutes likely includes interference. `FSEITSSGDYR` at m/z 631.2884 has an M+1 near 631.790, close to the native SusD prediction of 631.7811. The [two traces](results136/early.tsv) correlate at 0.983–0.991 in all six runs; four have direct fragmentation support for the interfering peptide. A smaller overlapping SusD signal remains possible.

**These observations cannot establish 95–100% occupancy.** A 19:1 intensity ratio would imply 95% modification at equal response per molecule, but 65.5% if the modified peptide responds ten times more strongly. Retention, ionization and fragmentation can all change with iodination. Neither a selected time window nor repeated spectra provide a calibrated count of molecules.

### Is iodoacetamide necessary to explain the signal?

Bagwan et al. (2018, preprint) reported tryptophan iodination in a mammalian proteome and proposed the cysteine-alkylating reagent iodoacetamide (IAA) as the probable iodine source. This motivates testing for evidence of alkylation in the bacterial samples. The [benchmark methods, §2.1](https://pmc.ncbi.nlm.nih.gov/articles/PMC9361346/) describe reduction and digestion without listing IAA, but do not document reagent use for each of the six runs.

A [15-peptide cysteine panel](results136/cys_archive.tsv) yielded 23 strict unmodified matches, including 21 for `HYAHVDCPGHADYVK` across all six runs. Both strict carbamidomethyl (CAM) candidates had a competing deposited identification, `NEEMETASRPFDATR`. No propionamide candidate passed. In the full proteome search, requiring ≥10 matched ions yielded **149 free-Cys scans versus one CAM candidate**. None of that candidate's 12 matched ions contained the cysteine.

This argues strongly against routine IAA treatment of these cultures. It does not rule out other sources of reactive iodine. The distinction matters because both the independent laboratory and the seawater study explicitly describe IAA use.

### Evidence across laboratories and species

* **[PXD066074 / MSV000098485](https://massive.ucsd.edu/ProteoSAFe/dataset.jsp?accession=MSV000098485), second laboratory (Stai et al., 2026).** In one T300 control run, our targeted search found three primary matches at 179.3–180.3 minutes (+0.4 to +1.8 ppm, marker 45–48%) and one deamidated candidate at 186.1 minutes (marker 58%). The primary apex was 18.9 times the local native-mass signal. A possible native match at 121.4 minutes had eight matched ions and warrants reinspection. The [published supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC13288928.1/msystems.00012-26-s0002.docx) specifies 30 mM IAA. This supports recurrence under a different preparation, not a quantitative occupancy estimate or an IAA-free replication.
* **[PXD005440](https://www.ebi.ac.uk/pride/archive/projects/PXD005440), strains H18/H38 (Howard-Varona et al., 2018).** Three identification files listed variable methionine oxidation but no CAM or propionamide. In two T240 peak lists, two to three precursors per file approached m/z 694.729, but each gave at most four weak backbone matches and no diagnostic marker. This is inconclusive. The strain 38 reference lacks the exact peptide, and database search settings alone do not document reagent use.
* **[PXD053874](https://www.ebi.ac.uk/pride/archive/projects/PXD053874), *C. lytica* (Gavriilidou et al., 2025).** None of 21 surveyed SusD/RagB sequences contained `GTDWGDNGVWR` or even `GTDW`. We did not search the raw files for this target. The sequence screen does not exclude more distant homologs.

The first two comparisons are supported by [retained numerical summaries](audit_inputs/verify-136/report_1_3_4.md), not by locally retained scan-level files. The second-laboratory mzML could not be retrieved again from MassIVE. We therefore give these comparisons less weight than the six fully reproducible culture runs.

## 3. Phenylalanine and tryptophan in seawater

We searched **all ten Clio peak lists** from [PXD018067](https://www.ebi.ac.uk/pride/archive/projects/PXD018067) (Breier et al., 2020) against 34,665 proteins predicted from the [nine named GenBank assemblies](public136/genomes.tsv) with Pyrodigal in metagenome mode (Hyatt et al., 2010; Larralde, 2022). The [Clio preprint's methods](https://doi.org/10.36227/techrxiv.12921530) specify IAA. We detected CAM on 17 distinct single-cysteine sequences versus one free-Cys sequence after collapsing I/L equivalents. `HYAHVDCPGHADYVK` was CAM-positive here but unmodified in culture. This provides a direct preparation contrast; CAM itself is not iodination. [Controls](results136/sea_cys.tsv)

Of 171,279 peak-list entries, 162,674 had at least nine peaks, matching the conjecture's denominator. These represent 160,303 distinct run/scan keys because some scans have multiple charge hypotheses. At ±10 ppm we recovered **35 W-marker entries**, as reported, and 25 F-marker entries representing 20 distinct F scans. At ±15 ppm the counts were 36 and 27. These retrospective filters reproduce compatible counts without establishing the original scoring rules. [Denominators](results136/denominators.tsv)

### The first phenylalanine of GFVGNDNFLTTGR

* `GFVGNDNFLTTGR` F2 matches eight distinct scans at 175, 250, 300, 400, 600 and 800 m. Four require a one-isotope precursor correction. Corrected errors range from −2.61 to +1.88 ppm. All eight have **11–12 matched b/y ions for F2 versus five for F8**, plus the shifted `GF` b2 and a2 ions and m/z 245.97742 at 30–42% of base intensity. The y6–y10 fragments include F8 without the shift. The strongest native precursor candidate has only three matches. [Individual scans and measured ions](results136/sea_strong.tsv)
* The same [open search](results136/open.tsv), without specifying iodine or F, gave **90 summed matches vs 47 for the next sequence** across 4,850,501 placements, with a shift of +125.89557 Da. Backbone ions alone tie F2 with the adjacent N-terminal glycine. The F-specific fragment and shifted dipeptide together favor F2.
* The sequence occurs at residues 177–189 (F178) in [two predicted 316-residue proteins](results136/carriers.tsv) from `GCA_965206595.1` and `GCA_965243025.1`. Another peptide shared only by these two proteins in this database, `DFDVPVEGER`, appears **unmodified** in eight scans from four of the same depth samples (8–10 ions). Their hydrophobic N termini are consistent with export, not proof of localization. This is neither a unique species identification nor two independent replications. [Carrier controls](results136/carrier_controls.tsv)
* We tested **all 19,958,400 distinct orderings** of the same modified residue composition ending in R by dynamic programming. Only two reached the observed 90 summed matches; neither exceeded it. They differ only by reversing the first two residues. Only the reported order occurs in the nine predicted proteomes, including I/L equivalents. For SusD, only a G/T swap at the N terminus beat the encoded order among 302,400 permutations; it retains the same modified W4 and is absent from strain 18. This measures sequence ambiguity, not statistical significance. [Exact order tests](results136/order_test.tsv)

### Search for a second phenylalanine site

The conjecture reports two F sites but does not identify their scans or establish that both came from Clio. Even an expanded [six-frame translation search](results136/sixframe.tsv) across the nine assemblies yielded no other F-marker-positive candidate with more than four matched ions. We excluded `FAEDLLFRLR`, a weaker lead without the marker, because 64 alternative residue orderings scored higher.

Four additional [marker-positive scans](results136/offcenter.tsv) carry 9–12 ions of the known F peptide but lack the required precursor match. We excluded them from the eight-scan total. A different pattern at 300 and 600 m (scans 43425 and 45119) includes m/z 245.977, 291.982 and 349.003, compatible with an iodinated terminal `GF`. Even allowing [nontryptic peptides and ±2 m/z offsets](results136/offcenter_candidates.tsv), neither scan gave more than five matched ions. These are leads for raw-file inspection, not another site identification.

### Other seawater observations

Four W-containing sequences also passed the ≥10-ion mono-I screen: `AQNVSSAGGWPEPTNK` (five scans), `STDGWGGLQSVR` (two), `SDGGAGAWNSPVTSR` (one) and `VDNVYVNEYAGGDLGQLWR` (one). The first has adjacent-position ambiguity and the last lacks the diagnostic ion. In the ±5 ppm monoiodine screen no reversed-sequence match exceeded six ions. Because the genomes came from the conjecture's positive set and we explored several filters, these results do not establish a global 1% false discovery rate. They also do not reproduce the full claim of nine sites in 55 spectra across multiple datasets.

Searching for [repeated mass gaps](results136/steps.tsv) without a sequence database identified a terminal step of ~354.982 Da, consistent with W plus iodine substitution and HNCO. It fits `AFHTLTGQAATWR` and a −14.016 Da relative best explained among single substitutions by `AFHTLSGQAATWR` (I/L unresolved). At ≥6 matched positions, 23 spectra support this family, 19 have y1 and y2, and six also have a shifted immonium ion near m/z 327.9941. The S variant is a spectral inference, not an exact match to the predicted genomes. `QLIAQETGWQPVR` and `DVVGGGGNPVAWWER` also give substantial fragment series at the proposed iodine-plus-HNCO and iodine-plus-CH₂ shifts, respectively. **A combined mass does not prove the assigned chemical groups.** [Variant competition](results136/variants.tsv) · [Expanded search](results136/challenges.tsv)

## 4. Candidate enzymes and structural selectivity

### What was already known

Fournier et al. (2014) showed that two vanadium-dependent haloperoxidases (VHPOs) from the marine flavobacterium *Zobellia galactanivorans* specifically oxidize iodide. In the iodine-accumulating bacterium *Arenibacter* sp. C-21, Ito et al. (2016) reported both SusD-family proteins and iodoperoxidase homologs. A subsequent grant report described iodine bound to a **tyrosine in a VHPO-like protein** in that strain (Amachi, 2020). These findings establish relevant precedents, but none identifies SusD tryptophan as a substrate.

[Conjecture 136](https://conjectures.claude.com/genome-gazing/136) already proposes the VHPO family as a possible source of iodine chemistry. Our contribution is the link between a particular *C. baltica* VHPO and the W91-bearing SusD through conserved gene spacing and protein detection in the same cultures.

### A conserved gene neighborhood with protein-level support

The 529-residue SusD protein lies in a [carbohydrate-utilization neighborhood](audit_inputs/verify-136/seq4/neighborhood_WP_029444996.tsv) with a SusC transporter, a LacI-family regulator and carbohydrate-processing enzymes. Among 28 annotated SusD/RagB proteins, only the W91 carrier lies within five coding sequences of the strain's sole annotated VHPO, [WP_029444998.1](https://www.ncbi.nlm.nih.gov/protein/WP_029444998.1). One GyrI-like gene separates the two. VHPO sits on the opposite strand from SusD, arguing against a shared operon.

Protein names alone do not capture the second candidate family. We searched the [PF07593](https://www.ebi.ac.uk/interpro/entry/pfam/PF07593/) profile at Pfam gathering thresholds using HMMER through PyHMMER (Mistry et al., 2021; Eddy, 2011; Larralde & Zeller, 2023). Nine strain 18 proteins matched, including `WP_029445532.1` near a different SusD and two VCBS repeat proteins, `WP_029444999.1` and `WP_029445000.1`, at positions +3 and +4 relative to the W91 carrier. The latter two are on the VHPO strand, just outside the conjecture's two-gene cutoff for binding proteins. [Domain scores](results136/domains.tsv)

Across the six cultures we detected nine distinct [VHPO-specific peptides](results136/expression.tsv) with ≥10 matched ions, including `FTVDTDDATR` in every run. The two neighboring PF07593 proteins had four and five distinct protein-specific peptides. The candidates were expressed under the conditions in which we detected modified SusD. Co-detection does not establish enzymatic activity or physical interaction.

We examined [14 RefSeq assemblies](results136/strains.tsv) for a natural comparison that would separate the candidates. Six carried the exact peptide. All six had a ≥98.9%-identical VHPO relative two coding sequences away and at least one nearby PF07593 hit; five had both neighboring hits. These related genomes demonstrate linkage but offer no clean test of which candidate matters. In contrast, in both seawater F-carrier genomes the PF22778 haloperoxidase-domain hits are far from the target, and no PF07593 hit lies within five predicted genes of it.

### W91 is more exposed than W97, although both approach the sugar

We used TM-align (Zhang & Skolnick, 2005) to superpose the strain 18 [AlphaFold model A0A1G7GZQ1](https://alphafold.ebi.ac.uk/entry/A0A1G7GZQ1) (Jumper et al., 2021; Varadi et al., 2024) onto both SusD copies in [3CK8](https://www.rcsb.org/structure/3CK8) (Koropatkin et al., 2008). We measured distances from the transformed indole rings to β-cyclodextrin specifically, excluding non-sugar molecules such as ethylene glycol. The full-length fits align 435–436 Cα atoms at 2.45–2.52 Å RMSD. **W91 lies 2.77–3.08 Å from the transferred sugar and W97 lies 4.65–4.79 Å away.** Both stay within 6 Å on restricted fits. These are modeled distances, not measured contacts in a *Cellulophaga* complex. [Fit sensitivity](results136/fits.tsv)

The W91 and W97 Cα atoms are only 7.63 Å apart, but their modeled rings expose approximately 23 and 2 Å² to solvent, respectively, by the method of Shrake & Rupley (1973). W97 is an excellent control for locating the modification within the peptide, but a poor control for chemical accessibility. W303 exposes ~80 Å² and also approaches the transferred sugar. Its fully tryptic peptide is 48 residues long, outside the standard search ranges, making it an informative future control.

## 5. A possible metal-associated form of the culture peptide

The third recurring precursor, 1444.362 Da (3+, m/z 482.461), co-elutes with the primary SusD peptide and shares b2, y1–y5 and the W marker. The ~56.918 Da difference is consistent in mass with cobalt minus two hydrogens, but not a simple iron-minus-hydrogen assignment. Mass agreement alone does not establish cobalt binding.

One nominal mass unit below that precursor we found a **nickel-compatible component**. Adding ⁵⁸Ni minus two H to iodinated SusD predicts a 3+ ion at m/z 482.12859, observed within 3.3 ppm in all six runs. Its trace correlates with the principal iodine peak (r = 0.92–0.98 within ±0.55 min). Predicted dehydrated nickel-retaining b3 and b4 fragments at m/z 312.01249 and 623.98845, together with both [⁶⁰Ni](https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ele=Ni) partners 1.99544 Da higher, occur in all six spectra of the cluster and none of the 12 primary/deamidated spectra. Median heavy/light ratios of 0.32 and 0.38 are near the elemental ratio of 0.385. The light fragments again differ by the iodinated-W step. [Per-run adduct evidence](results136/adduct.tsv)

The central 482.461 peak is too intense for a simple nickel isotope series. Its identity remains unresolved. This exploratory finding neither replaces iodine in the primary peptide nor establishes physiological metal binding.

## 6. What would settle the conjecture?

**The central uncertainty is when the modification formed.** A binding pocket can favor one aromatic ring over another, and a haloperoxidase can generate diffusible reactive halogen (Baumgartner & McKinnie, 2021). Direct enzymatic modification, chemistry in the culture medium and reactions during sample handling could leave identical final peptides. The spectra do not establish a physiological benefit, a particular ring position or a requirement for iodine.

The highest-value remaining computational work is to compare exact scan lists with the conjecture's authors, reassess the possible native spectrum from the second laboratory, and seek an F-site replication without IAA. The additional seawater, soil and bog cohorts, the horse-cartilage comparison and the full cross-species structural and phylogenetic tests were outside this analysis. They could clarify prevalence and replication. Counting repeated scans or contrasting unmatched preparation protocols cannot by itself establish timing.

**Decisive experimental comparison.** Compare rapidly quenched intact-cell material with matched post-lysis and cell-free controls under iodine-free processing, including a distinguishable unmodified SusD spike at lysis and an IAA-exposed comparison. Quantify native and modified W91 against authentic standards. A pre-existing signal confined to endogenous SusD would support formation before lysis; modification of the spike would implicate handling.

Separately compare iodide availability and the presence, loss and restoration of VHPO while normalizing to total SusD. Loss and rescue would implicate VHPO, but direct substrate recognition would still need to be distinguished from diffusible iodine chemistry. The F carrier needs its own timing and identity controls. A positive W91 result alone cannot settle the phenylalanine claim.

## Data and reproducibility

The [reproduction guide](REPRODUCE-136.md) links the analysis scripts, input manifests and search criteria. Integrity checks covered all 113 archived entries, 13 recorded script/table hashes, the six downloaded culture files, the strain 18 protein and annotation references, and the scoring flags for 443,440 targeted-search rows. The marker, peptide and open-mass searches reuse the same spectra; their agreement tests the assignments, not independent biological replication.

## References

### Prior observations and interpretation

* Fournier JB et al. (2014). [The vanadium iodoperoxidase from the marine Flavobacteriaceae species *Zobellia galactanivorans* reveals novel molecular and evolutionary features of halide specificity in the vanadium haloperoxidase enzyme family](https://doi.org/10.1128/AEM.02430-14). *Applied and Environmental Microbiology*.
* Ito K et al. (2016). [Draft genome sequence of *Arenibacter* sp. strain C-21, an iodine-accumulating bacterium isolated from surface marine sediment](https://doi.org/10.1128/genomeA.01155-16). *Genome Announcements*.
* Amachi S (2020). [A comprehensive study on iodine-metabolizing bacteria: Exploring the origin of thyroid hormones](https://kaken.nii.ac.jp/en/grant/KAKENHI-PROJECT-17H03788/). KAKENHI 17H03788, final research report.
* Bagwan N et al. (2018). [Comprehensive quantification of the modified proteome reveals oxidative heart damage in mitochondrial heteroplasmy](https://doi.org/10.1101/296392). *bioRxiv* preprint, Fig. 2E and accompanying text.
* Baumgartner JT & McKinnie SMK (2021). [Investigating the role of vanadium-dependent haloperoxidase enzymology in microbial secondary metabolism and chemical ecology](https://doi.org/10.1128/msystems.00780-21). *mSystems*.

### Experimental data and reference structure

* Lee JY et al. (2022). [Uncovering hidden members and functions of the soil microbiome using de novo metaproteomics](https://doi.org/10.1021/acs.jproteome.2c00334). *Journal of Proteome Research*. Training collection: PXD010000.
* Stai AJ et al. (2026). [Detection and characterization of protein methylation in bacteriophages and their host, *Cellulophaga baltica*, during infection](https://doi.org/10.1128/msystems.00012-26). *mSystems*. PXD066074 / MSV000098485.
* Howard-Varona C et al. (2018). [Multiple mechanisms drive phage infection efficiency in nearly identical hosts](https://doi.org/10.1038/s41396-018-0099-8). *The ISME Journal*. PXD005440.
* Gavriilidou A et al. (2025). [*Pseudosulfitobacter pseudonitzschiae* hitchhikes on gliding colonies of *Cellulophaga lytica*](https://doi.org/10.1093/ismeco/ycaf118). *ISME Communications*. PXD053874.
* Breier JA et al. (2020). [Revealing ocean-scale biochemical structure with a deep-diving vertical profiling autonomous vehicle](https://doi.org/10.1126/scirobotics.abc7104). *Science Robotics*. PXD018067.
* Koropatkin NM et al. (2008). [Starch catabolism by a prominent human gut symbiont is directed by the recognition of amylose helices](https://doi.org/10.1016/j.str.2008.03.017). *Structure*. PDB 3CK8.

### Computational methods and resources

* Kim S & Pevzner PA (2014). [MS-GF+ makes progress towards a universal database search tool for proteomics](https://doi.org/10.1038/ncomms6277). *Nature Communications*. Used for the deposited identifications, not our open-mass scoring.
* Hyatt D et al. (2010). [Prodigal: prokaryotic gene recognition and translation initiation site identification](https://doi.org/10.1186/1471-2105-11-119). *BMC Bioinformatics*.
* Larralde M (2022). [Pyrodigal: Python bindings and interface to Prodigal, an efficient method for gene prediction in prokaryotes](https://doi.org/10.21105/joss.04296). *Journal of Open Source Software*.
* Mistry J et al. (2021). [Pfam: The protein families database in 2021](https://doi.org/10.1093/nar/gkaa913). *Nucleic Acids Research*.
* Eddy SR (2011). [Accelerated profile HMM searches](https://doi.org/10.1371/journal.pcbi.1002195). *PLoS Computational Biology*.
* Larralde M & Zeller G (2023). [PyHMMER: a Python library binding to HMMER for efficient sequence analysis](https://doi.org/10.1093/bioinformatics/btad214). *Bioinformatics*.
* Zhang Y & Skolnick J (2005). [TM-align: a protein structure alignment algorithm based on the TM-score](https://doi.org/10.1093/nar/gki524). *Nucleic Acids Research*.
* Jumper J et al. (2021). [Highly accurate protein structure prediction with AlphaFold](https://doi.org/10.1038/s41586-021-03819-2). *Nature*.
* Varadi M et al. (2024). [AlphaFold Protein Structure Database in 2024: providing structure coverage for over 214 million protein sequences](https://doi.org/10.1093/nar/gkad1011). *Nucleic Acids Research*.
* Shrake A & Rupley JA (1973). [Environment and exposure to solvent of protein atoms. Lysozyme and insulin](https://doi.org/10.1016/0022-2836(73)90011-9). *Journal of Molecular Biology*.
