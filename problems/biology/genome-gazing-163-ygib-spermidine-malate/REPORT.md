# Evidence for a spermidine–malate chain at the C terminus of YgiB

**Research contribution to [Genome Gazing Conjecture 163](https://conjectures.claude.com/genome-gazing/163)** · 17 December 2026

## 1. What the public data establish

**YgiB carries a substantial C-terminal modification. Its fragments favor a chain containing spermidine and a linker with the composition of malic acid. Whether YgiC makes or attaches that chain remains open.**

Conjecture 163 [1] proposes that bacterial YgiC/YjfC-type ligases modify the tails of proteins encoded by neighboring genes. It reports extra masses of 856.62 and 1,099.78 Da and proposes alternating spermidines and unidentified diacids. We asked three questions: Where is the added mass? What chemical units account for it? Can we identify the enzyme from the available data?

### Principal findings

1. **Location.** Two biological replicates identify the modified 38-residue tail of *Escherichia coli* YgiB. In a separate tryptic dataset, two fragment pairs from *Klebsiella pneumoniae* reconstruct additions of **1,099.780604 and 1,099.780924 Da**. One break separates the last glycine from the rest of the peptide and leaves the entire addition on that glycine.
2. **Composition.** The 243.158 Da repeat fits one spermidine plus one malic acid minus two waters. More importantly, two *Enterobacter cloacae* spectra contain fragments from cuts **inside** the repeat. They favor this division of the mass over a chain of hydroxyspermidine and succinate, which has the same intact mass.
3. **Length.** Peptide fragments support both the four- and three-repeat assignments. A two-repeat candidate recurs under three acquisition methods, but its sequence evidence is insufficient. Fragmentation of longer chains can itself generate shorter ions.
4. **Biological attribution.** Among 1,491 DUF1190 proteins with a likely nearby ligase, 1,462 end in glycine or serine. The association extends beyond the exact sequence motif in the conjecture. However, a comparison of duplicated gene pairs shows that shared ancestry can account for much of the pairing signal.

### Scope of the contribution

We combined two public mass-spectrometry studies, four strain proteomes containing 18,539 proteins, and a separate UniProt family analysis. The tryptic screen covered **75,327 tandem spectra across 13 runs**, counting overlapping analyses of the same run only once. The most informative data came from the longer, 14-samples-per-day acquisitions. We also examined the literature and a public mutant-study sample map for evidence of direct catalysis.

This work provides a testable chemical assignment and strengthens the case for a protein substrate. It does not establish L-malate stereochemistry, the precise bonds, modification occupancy, or a family-wide enzyme mechanism.

## 2. Identifying the protein and locating the modification

### A long peptide anchors the assignment to YgiB

We searched the spectra acquired by Kline et al. [2] in [MSV000091610](https://massive.ucsd.edu/ProteoSAFe/QueryMSV?id=MSV000091610) for the 38- and 44-residue C-terminal peptides of *E. coli* YgiB. We extracted the target scans with ThermoRawFileParser [3]. The 38-mer corresponds to residues 186–223 of the [K-12 reference P0ADT2](https://www.uniprot.org/uniprotkb/P0ADT2/entry) [4]:

`PKPATTTTVTRGGFGESVAKQSTMQRSATGTSSRSMGG`

Its predicted unmodified neutral mass is 3,814.869033 Da; the four-repeat model gives 4,914.649533 Da. A search without high-field asymmetric waveform ion mobility spectrometry (FAIMS) produced no confident assignment in the two acetate runs examined. In `noFAIMS_AC_bio1_tech1`, none of 93 precursor matches had the expected charge. Four additional isotope-adjusted candidates lacked persuasive sequence or isotope support. Mass spacing alone was unreliable: a permissive three-peak ladder search returned matches in 18,935 of 21,559 spectra.

With FAIMS at −40 V, the 38-mer was identified in **both biological replicates examined** from *E. coli* ATCC 25922. In `Ecoli_FAIMS_AC_bio1_tech1.raw`, scan 720 selected m/z 547.07900 at 9+ and 5.921 min (−0.8 ppm). In `Ecoli_FAIMS_AC_bio2_tech1.raw`, scan 716 selected 546.96700 at 9+ and 5.862 min, one isotope interval below the predicted monoisotopic position. The measured isotope envelope supports the assignment. Neither window provided comparably clean 44-mer fragmentation.

At ±6 ppm, counting each sequence position once per ion series, scans 720 and 716 matched 9 and 1 unmodified N-terminal **b** ions, and 26 and 12 modified C-terminal **y** ions. Requiring a second isotope at the same charge retained **22 and 10** positions in total. The best of 2,000 composition-preserving shuffles retaining the first two and last four residues matched only 11 and 6. Neither scan matched unmodified y positions at this tolerance.

### A short peptide locates the addition on the final glycine

The fully tryptic tail **SMGG** weighs 350.126005 Da. In the independent tryptic study by Abele et al. [5], *K. pneumoniae* DSM 30104 run `BBM_441_P110_31_MIA_004`, scan **794** selected m/z 363.483269 at 4+. Two complementary breaks reconstruct the added mass without using the selected precursor mass:

- **SM | GG:** b2⁺ 219.079849 and y2³⁺ 411.618622 give **+1,099.780604 Da**.
- **SMG | G:** b3⁺ 276.101593 and y1³⁺ 392.611481 give **+1,099.780924 Da**.

For each break, add the b-ion m/z to three times the y-ion m/z, then subtract four proton masses and the neutral SMGG mass. These are two mass balances in one spectrum, not independent biological replicates. The unmodified SMG fragment and modified terminal G strongly favor attachment at the terminal carboxyl. The exact single-residue localization is in *K. pneumoniae*; Gly223 is the corresponding proposed site in *E. coli*.

## 3. Testing the assignment across strains and chain lengths

The [Abele et al. dataset, MSV000096603](https://massive.ucsd.edu/ProteoSAFe/QueryMSV?id=MSV000096603) [5] provides different acquisition gradients for the same strains. Here **SPD means samples per day**, not spermidine. We used the deposited sample metadata to match *E. cloacae* DSM 30054, *E. fergusonii* DSM 13698, *Salmonella enterica* DSM 9386 and *K. pneumoniae* DSM 30104 across gradients. Repeated acquisitions are not necessarily independent cultures.

### Sequence specificity and background

We searched four NCBI RefSeq proteomes [6] for fully tryptic peptides with no missed cleavages, cutting after K/R except before P. With the same fixed terminal mass addition, standard residues and ±10 ppm precursor tolerance, each proteome had just one compatible peptide: the terminal SMGG of its DUF1190 protein. Section 8 lists the exact assemblies and protein accessions. This does not exclude unexpected processing, alternative modifications, incomplete annotations or co-isolation.

**80 SPD.** All four strains had early SMGG +1,099.78 precursor matches near 1.3–1.6 min. Modified y2³⁺ appeared in *E. cloacae* scan 847, *E. fergusonii* 713 and *S. enterica* 712. Scan 847 also contained a modified y1³⁺ candidate at 392.608765. These sparse spectra alone did not establish the structure. At ±15 ppm, m/z 267.113 and 363.180 appeared in 508 and 255 of 15,126 *E. cloacae* MS2 spectra, respectively. We excluded these nonspecific peaks as evidence.

**38 SPD and reproducibility data.** In *E. cloacae* `BBM_428_P110_31_MIA_009_30`, scan 882, modified y2³⁺ was the base peak at 411.618256, with isotopes at 411.952515 and 412.289612. *E. fergusonii* 742 and *S. enterica* 789 also matched y2. In *E. coli* DSM 30083 run `BBM_749_P110_38_MIA_049`, scan 638 selected the M+1 isotope at 363.733337 and contained 411.620453/411.954254 and SM-related fragments. Scans 46 and 1152 were inconclusive. We did not securely identify the YjfM tail GHWGG.

**14 SPD.** Scan 794 also contains y3³⁺ 455.298523. Scan 797 of the same run repeats all five b2, b3, y1, y2 and y3 matches from a 3+ precursor, although its charge precludes interpreting the 1+/3+ products as a complementary pair. Only those two of 8,006 early MS2 spectra contained all five masses at ±10 ppm. Both were among the 11 full-form precursor matches. This is a background check, not a global false-discovery rate.

**Shorter forms.** *K. pneumoniae* 813 and *E. fergusonii* 771 contain b2⁺ and the shorter modified y2²⁺, giving +856.623177 and +856.623497 Da. *E. cloacae* scans 801, 783 and 749 at 14, 38 and 80 SPD match SMGG +613.463916 at 2+ within 2.7 ppm. Nearby isotope pairs support this candidate, but definitive backbone fragments are missing.

## 4. Why malate is a candidate for the unidentified diacid

Let **S** be free spermidine, C₇H₁₉N₃, 145.157898 Da; **W** be water, 18.010565 Da; and **D** be the proposed free diacid. If each repeat forms two amide bonds, its net mass is **R = S + D − 2W**. Attaching the first amine to the protein adds **S − W = 127.147333 Da**. The total shift is therefore **S − W + nR**.

For a repeat of C₁₁H₂₁N₃O₃, 243.158292 Da, the inferred diacid is **C₄H₆O₅, 134.021523 Da**, the composition of malic acid. The model predicts:

- **Three repeats:** four spermidines and three diacids minus seven waters; net C₄₀H₈₀N₁₂O₈, **+856.622208 Da**.
- **Four repeats:** five spermidines and four diacids minus nine waters; net C₅₁H₁₀₁N₁₅O₁₁, **+1,099.780499 Da**.

The repeat formula was unique within ±0.002 Da of 243.158 under a bounded search: C 1–20, N and O 0–10 each, S and P 0–2 each, nonnegative hydrogen count and integral nonnegative conventional unsaturation. This identifies a plausible composition, not a molecule. Even free Lys–Pro shares the formula; its protonated mass of 244.165568 is not diagnostic.

With ordinary spermidine fixed, replacing one malate with succinate, fumarate, glutarate or aspartate changes the expected mass by −15.994915, −18.010565, −1.979265 or −0.984016 Da, respectively. But adding one oxygen to an amine while replacing malate with succinate preserves the total mass. **Only fragments that separate the amine from the linker can test where that oxygen resides.**

### What the long *E. coli* spectra can and cannot show

Both FAIMS scans from the Kline et al. dataset [2] contain an 8+ product near m/z 584.9437 consistent with loss of one repeat, with six and five consecutive isotopic peaks. A further water loss gives m/z 582.6924. A candidate chain fragment near 438.3237 matches doubly protonated S + 3R in both scans, but only the first shows its next isotope. It cannot be the complement of the 8+ product: the masses do not balance and 8+ plus 2+ exceeds the 9+ precursor charge.

Neither scan showed a convincing series of two to four successive repeat losses. The HCD 33 acquisition starts at m/z 400, excluding the free amine and many candidate linker products. Loss of two waters was stronger than the intact precursor signal in both spectra, but the peptide itself has eight threonines and six serines. Dehydration cannot distinguish the proposed structures.

The full form dominated the sampled MS1 signal. In scans 580–870, 16 and 10 scan/charge combinations passed a four-isotope filter for this form; none did for the unmodified or three-repeat forms. Different charge distributions, transmission, recovery and fragmentation prevent conversion of these signals into a percentage of cellular YgiB modified.

## 5. Testing the repeat chemistry with complementary fragments

The key comparison comes from two adjacent *E. cloacae* spectra in the 14-SPD run `BBM_429_P110_31_MIA_009` [5]. The 2+ precursors at **604.379972** (scan 780) and **725.959456** (781) differ by **243.158968 Da** after charge correction. They allow us to ask whether the same break leaves the same peptide-side mass while the detached chain gains one repeat.

### Two predicted breaks

Cutting after the first amine predicts protonated SMGG plus the cap at **478.280615**. Cutting after the following linker predicts **576.281009**. The difference, 98.000394 Da, is the proposed diacid minus two waters. Each 2+ precursor can yield two singly charged partners.

- **Scan 780, three repeats.** The first pair is 478.281616 and 730.480469. The second is 576.283020 and 632.480652. All four products are within 3.5 ppm of prediction.
- **Scan 781, four repeats.** The corresponding pairs are 478.277344 and 973.631165, then 576.280090 and 875.636169. The first requires a 10 ppm window; the second survives 5 ppm. Additional peptide-side peaks at 721.444702, 964.595276 and 1,207.749512 fit successive repeat counts, with the 721 peak the least precise at +8 ppm.

The 576 peak stays fixed across both spectra while its partner moves from 632 to 875. This behavior is more informative than finding a single 243 Da spacing in a crowded spectrum.

### Amine products and competing models

The expected protonated amine is 146.165174. We observed 146.165466 in scan 781 and 146.165222 in *K. pneumoniae* scan 794. The latter also contains candidate S + R and doubly charged S + 3R ions. Scan 797 contains 389.323364 and 632.481079, consistent with S + R and S + 2R. Only four of 8,006 early spectra contained the amine mass within 10 ppm, two with full-form precursors. No comparably persuasive free malyl marker was established.

For the succinate model, the intact mass requires all but one amine to carry an additional oxygen. We tested every position of the ordinary amine. At ±10 ppm, counting each predicted side of a cut once across charges 1 and 2, the malate model matched **6 versus at most 3** sides in scan 780 and **10 versus at most 5** in scan 781. Each scan had two complete singly charged pairs versus at most one under the alternative. At 5 ppm the malate model retained five and six sides, respectively.

We also shifted the internal mass division by 0.05–35 Da in both directions while keeping the cap, repeat and precursor fixed. The proposed split matched three and five diagnostic sides; none of 20,000 alternative splits matched more than two in either scan. These exploratory comparisons exclude isotope rescue, rearrangements and neutral losses. They favor the proposed split over the tested alternatives but do not assign stereochemistry, connectivity or a formal probability.

## 6. How strongly does the evidence implicate YgiC?

### Gene neighborhoods and terminal sequence

We selected DUF1190 proteins by Pfam annotation (PF06693), not by the GG[FYW]G motif. In UniProt release 2026_04 [4, 7], 1,491 of 1,797 single-proteome DUF1190 entries had a candidate ligase nearby: PF03738, 300–520 residues, no PF05257. We used a shared locus-tag prefix and a numerical difference of 1 or 5 to accommodate common numbering conventions. These are proxies for gene order, not verified coordinates. No PF03738 + PF05257 control met the same proximity rule. The control family was less abundant.

Among the 1,491 likely neighbors, **1,462 ended in glycine or serine**. Giving each of 281 genus-name groups equal weight, G/S occurred at 95.3% of final positions versus 56.4% at positions −4 through −12. Even the 191 proteins lacking the exact motif showed 84.0% versus 57.6%. Conversely, all 16 motif-positive proteins in proteomes without a qualifying ligase ended in G/S; six such proteomes contained shorter PF03738 entries. An apparent absence may reflect annotation or filtering.

These results concern the fraction of **DUF1190 proteins** near a ligase. The conjecture’s 56.5% [1, Fig. 1b] concerns the fraction of **ligases** near any qualifying tail. The denominators and datasets differ.

### A test of partner specificity

In 83 proteomes containing two distinct nearby pairs, we chose a comparator from another genus using only ligase sequence similarity. We then asked whether the neighboring proteins independently recovered the same pairing. Their last 12 residues agreed in 74 cases, disagreed in two and tied in seven. Their last 60 residues agreed in 82 of 83. **Removing the last 60 residues gave 83 of 83.** The pairs appear evolutionarily stable, but the tail does not outperform the protein core. Shared inheritance remains sufficient to explain this result.

### What the literature and perturbation data add

We screened the conjecture’s 13 references and searched PubMed, Europe PMC and the web for YgiB, YgiC, DUF1190, malate, malyl–spermidine and the characteristic masses. We found no direct demonstration of this modification by YgiC and no prior explicit assignment of malate to YgiB in the material examined. Coverage varied by paper, so this is not a priority claim.

Pederick et al. [8] showed that YgiC and YjfC ligate spermidine to triglycine. Liu et al. [9, Fig. 2] reported fungal malyl-Ile-putrescine, but Cp1B couples a diacid to an amino acid and a separate enzyme, Cp1D, installs the polyamine in the characterized pathway. This is an analogy, not evidence of YgiC polymerization. Published deletion phenotypes [10] concern paired genes. The [PXD023945 sample map](https://ftp.pride.ebi.ac.uk/pride/data/archive/2021/08/PXD023945/Sample_mapping.csv) [11] contains no targeted deletion of either ligase or proposed substrate.

## 7. What would resolve the conjecture?

**The evidence supports a modified protein tail more strongly than it supports a specific catalyst.** YgiC might build the chain, attach a preformed chain, add only the first amine, or participate in a pathway in which another enzyme modifies YgiB. These mechanisms can yield the same fragment spectra. The predicted export of YgiB [10] also leaves the timing and cellular location of any encounter unresolved.

### Decisive observations

**Direct catalysis.** Compare purified full-length YgiB with and without active YgiC in a defined cell-free system. The decisive positive result is formation of the native terminal fragment signature only with active enzyme. Distinguish a single amine addition from chain extension, and distinguish incorporation of individual labeled building blocks from attachment of a preformed chain. A negative result alone could reflect a missing partner.

**Physiological role.** Compare modified-to-total YgiB in the presence, absence and restoration of YgiC activity, accounting for possible YjfC redundancy. Demonstrating the same relationship for independent, divergent pairs would address the broader family claim. Public data containing such contrasts could still advance the question computationally.

**Chemical identity.** Compare material from the isolated conjugate with authentic standards. Chiral analysis is needed for D- versus L-malate; structural analysis is needed to exclude other C₄H₆O₅ linkers such as diglycolic acid and to determine which amine nitrogens are linked. Detecting free malate in a bulk hydrolysate would not establish its origin.

### Scope of the evidence

This is a targeted reanalysis, not a replication of the full GTDB or all-strain survey [1]. Kline et al. [2] and Abele et al. [5] generated the spectra. The proposed linker assignment, complementary mass reconstructions and competing-model scores are interpretations of those data in this contribution.

The four complete 80-SPD screens comprise 58,385 MS2 spectra. The first three minutes of four 14-SPD runs, four 38-SPD runs and one *E. coli* reproducibility run contribute 8,006, 6,295 and 2,641 respectively. Together these give **75,327**. The ten-run reanalysis of 32,068 includes the full *E. cloacae* 80-SPD run, already counted above. The four 80-SPD search summaries are in `conjecture-163-artifacts.zip`. Native FAIMS retrieval covered the early scan windows, not complete raw files.

**Conclusion.** The public spectra favor a terminal spermidine–malate model for YgiB. The identity of the catalyst and the generality of the proposed reaction across the ligase family remain open.

## 8. Computational methods and reproducibility

### Spectra and mass matching

ThermoRawFileParser v2.0.0-dev [3] extracted vendor-centroided data from scans 580–870 in each FAIMS replicate. We compared monoisotopic b/y predictions over charges 1–9 with the observed peaks. The isotope check used a spacing of 1.003355 Da divided by charge. The 2,000 shuffled controls used seed 163. The tryptic analysis read deposited mzML files [5] and allowed the monoisotopic or M+1 precursor at the reported charge. Product-ion comparisons used ±10 ppm unless stated otherwise.

The chain test used 2+ SMGG precursors selected at the monoisotopic mass. We counted each side of a predicted cut once, even if both charges matched. The 20,000 controls shifted only the internal split, using 10,000 evenly spaced offsets in each direction. These are mass partitions, not distinct chemical structures. The spectra were inspected before scoring.

### Reference sequences and pairing

The sample metadata in MSV000096603 [5] link each strain to a RefSeq assembly [6]. The terminal SMGG matches were:

- *E. cloacae* DSM 30054 — [GCF_000755525.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000755525.1/) · [WP_013098745.1](https://www.ncbi.nlm.nih.gov/protein/WP_013098745.1)
- *E. fergusonii* DSM 13698 — [GCF_000026225.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000026225.1/) · [WP_000831540.1](https://www.ncbi.nlm.nih.gov/protein/WP_000831540.1)
- *S. enterica* DSM 9386 — [GCF_008692845.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_008692845.1/) · [WP_000831527.1](https://www.ncbi.nlm.nih.gov/protein/WP_000831527.1)
- *K. pneumoniae* DSM 30104 — [GCF_001590945.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_001590945.1/) · [WP_002916849.1](https://www.ncbi.nlm.nih.gov/protein/WP_002916849.1)

We queried bacterial reference proteomes in UniProtKB [4] for Pfam PF03738 or PF06693 [7], retaining entries linked to one proteome. The motif had to end at least three residues before the terminus. For each duplicated pair, we selected the best other-genus match by summed Jaccard similarity of ligase four-residue sequence words. We compared both possible partner assignments using three-residue words from the indicated tail or core region.

### Reproducing the principal checks

With the accompanying archive, scripts and `results/` files, run these offline checks using Python 3.12, NumPy, requests and lxml:

```text
python audit163.py
python top163.py results/11.top.json results/21.top.json
python chain163.py ec14 kp14 se14 ferg14 ec38 kp38 se38 ferg38
python families163.py --offline
```

Saved outputs include `product_ions.csv`, `chain.csv`, `families.csv` and `pairs.csv`. The offline family command summarizes saved annotations; rebuilding the cohort and pairing analysis requires the UniProt sequences.

### AI assistance

Generative AI tools assisted with literature searches, hypothesis development, code generation and execution, interpretation of spectra, and drafting and editing this report. No new laboratory measurements were made. The proposed chemical structure and enzyme assignment have not been independently validated experimentally.

## 9. References

1. Claude Conjectures. [Bacterial ligases that attach spermidine to small peptides may also modify proteins encoded by neighboring genes](https://conjectures.claude.com/genome-gazing/163). *Genome Gazing*, conjecture 163, version 2, 17 December 2026. See Fig. 1 and the supporting spectral analysis.

2. Kline JT, et al. Improved label-free quantification of intact proteoforms using field asymmetric ion mobility spectrometry. *Anal Chem.* 2023;95:9090–9096. [doi:10.1021/acs.analchem.3c01534](https://doi.org/10.1021/acs.analchem.3c01534) · [MassIVE MSV000091610](https://massive.ucsd.edu/ProteoSAFe/QueryMSV?id=MSV000091610).

3. Hulstaert N, et al. ThermoRawFileParser: modular, scalable, and cross-platform RAW file conversion. *J Proteome Res.* 2020;19:537–542. [doi:10.1021/acs.jproteome.9b00328](https://doi.org/10.1021/acs.jproteome.9b00328) · [Software releases](https://github.com/compomics/ThermoRawFileParser/releases).

4. The UniProt Consortium. UniProt: the Universal Protein Knowledgebase in 2025. *Nucleic Acids Res.* 2025;53:D609–D617. [doi:10.1093/nar/gkae1010](https://doi.org/10.1093/nar/gkae1010). Data: [UniProtKB](https://www.uniprot.org/), release 2026_04; *E. coli* [YgiB, P0ADT2](https://www.uniprot.org/uniprotkb/P0ADT2/entry) and [YjfM, P39295](https://www.uniprot.org/uniprotkb/P39295/entry).

5. Abele M, et al. Proteomic diversity in bacteria: insights and implications for bacterial identification. *Mol Cell Proteomics.* 2025;24:100917. [doi:10.1016/j.mcpro.2025.100917](https://doi.org/10.1016/j.mcpro.2025.100917) · [MassIVE MSV000096603](https://massive.ucsd.edu/ProteoSAFe/QueryMSV?id=MSV000096603).

6. O’Leary NA, et al. Reference sequence (RefSeq) database at NCBI: current status, taxonomic expansion, and functional annotation. *Nucleic Acids Res.* 2016;44:D733–D745. [doi:10.1093/nar/gkv1189](https://doi.org/10.1093/nar/gkv1189). Versioned assemblies and protein records are listed in section 8.

7. Paysan-Lafosse T, et al. The Pfam protein families database: embracing AI/ML. *Nucleic Acids Res.* 2025;53:D523–D534. [doi:10.1093/nar/gkae997](https://doi.org/10.1093/nar/gkae997). Families: [PF06693](https://www.ebi.ac.uk/interpro/entry/pfam/PF06693/), [PF03738](https://www.ebi.ac.uk/interpro/entry/pfam/PF03738/) and [PF05257](https://www.ebi.ac.uk/interpro/entry/pfam/PF05257/).

8. Pederick JL, et al. *Escherichia coli* YgiC and YjfC possess peptide–spermidine ligase activity. *Biochemistry.* 2023;62:899–911. [doi:10.1021/acs.biochem.2c00592](https://doi.org/10.1021/acs.biochem.2c00592).

9. Liu M, et al. Enzymatic combinatorial synthesis of E-64 and related cysteine protease inhibitors. *Nat Chem Biol.* 2025;21:1783–1793. [doi:10.1038/s41589-025-01907-2](https://doi.org/10.1038/s41589-025-01907-2).

10. Dhamdhere G, Zgurskaya HI. Metabolic shutdown in *Escherichia coli* cells lacking the outer membrane channel TolC. *Mol Microbiol.* 2010;77:743–754. [doi:10.1111/j.1365-2958.2010.07245.x](https://doi.org/10.1111/j.1365-2958.2010.07245.x).

11. Mateus A, et al. Transcriptional and post-transcriptional polar effects in bacterial gene deletion libraries. *mSystems.* 2021;6:e00813-21. [doi:10.1128/mSystems.00813-21](https://doi.org/10.1128/mSystems.00813-21) · [PRIDE PXD023945](https://www.ebi.ac.uk/pride/archive/projects/PXD023945).
