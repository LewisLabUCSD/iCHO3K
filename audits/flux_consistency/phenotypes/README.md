# Biological tasks and independent gene-dependency comparison

These in-memory assays use the corrected generic JSON. The producer export has the same stoichiometry, reaction bounds and GPRs. Growth assays select each biomass reaction by ID. Fluxes are in mmol/gDW/h and biomass in h⁻¹. The added metabolite sinks, pathway restrictions and nutrient omissions exist only in the indicated assay.

## Media and objectives

- The **glucose challenge** permits glucose uptake up to 10, with oxygen, water, protons, bicarbonate, ammonium, sulfate and inorganic phosphate up to 1,000. All other nutrient, exchange and sink imports are closed. Secretion is allowed. Each demand consumes one complete molecule, except the acetyl-unit assay, which converts mitochondrial acetyl-CoA to free CoA. Replacing a withdrawn cofactor costs cofactors and precursors. A whole ATP demand measures adenylate synthesis, whereas ATP maintenance measures energy turnover.
- The **defined omission medium** adds all 20 proteinogenic amino acids up to 1 each and biotin, pantothenate, folate, riboflavin, pyridoxine, thiamine, nicotinamide, choline and inositol up to 0.01 each. The shipped maintenance minimum is zero. No empirical growth rate or lipid input is supplied. The absolute growth ceilings in this synthetic medium should be read as capacities. The baseline and each omission use the same bounds. The separate “plus shipped sinks” arm restores the four original small precursor imports.
- The **anoxic oxidation-only assay** allows glucose import up to 10, CO₂ secretion, and exchange of water and protons. All other boundaries are sealed, including oxygen, so the cell cannot excrete lactate or import an alternative electron acceptor. ATP maintenance is maximized. Additional assays separately prevent flux through individual candidate reactions and the class of concrete imbalanced reactions. ATP production under strictly anaerobic fermentation with a reduced product is biologically possible. The oxidation-only net exchange is the conservation test.
- Maximization uses SciPy HiGHS. For each reported pFBA witness, a second LP fixes the optimal task value and minimizes the sum of absolute fluxes. Witness tables list fluxes above 10⁻⁷ in magnitude. A single witness gives one pathway. A paired change in the *maximum* provides independent evidence of a bottleneck.

## Findings

- All nine generally essential amino acids fail the de novo synthesis assay, and withdrawing any one prevents growth on each of the three biomass objectives. The model synthesizes proline and arginine from glucose and tolerates withdrawal of either. CHO-K1 experiments reported proline dependence and sensitivity to arginine withdrawal. The generic genome-level capacity includes reactions that a particular cell line may not express. Cysteine production is zero with sulfate as the only sulfur input, yet withdrawal of extracellular cysteine alone permits growth in the presence of methionine. Culture medium and clone matter for these comparisons. [CHO auxotrophy studies](https://pmc.ncbi.nlm.nih.gov/articles/PMC5132346/) · [CHO-K1 omission assays](https://pmc.ncbi.nlm.nih.gov/articles/PMC9560156/)
- The model synthesizes α-linolenate, EPA and DHA without an organic fatty-acid precursor. With the six C22/C24 chain-identity errors restricted simultaneously, each capacity falls to zero. Suppressing only HACD224 leaves α-linolenate production at 1.8873. A single change to the reverse desaturation, ligation or transport step likewise leaves alternative routes. Native mammalian cells require a precursor supplying the omega-3 chain family. [Experimental comparison with animals engineered to synthesize essential fatty acids](https://pmc.ncbi.nlm.nih.gov/articles/PMC4023978/)
- PDHm supplies the full fixed acetyl demands of 1, 10 and 20 in the parsimonious solutions. At maximal demand, the model diverts 19.5263 through DRPA and supplies 26.5088 acetyl units. Restricting DRPA drops the upper bound to 20 and PDHm supplies all 20 in that solution. Intracellular CHO isotope evidence supports pyruvate oxidation, and human DERA has been validated under nucleotide/energy stress. Neither experiment establishes the 73.7% acetaldehyde contribution at artificial maximal demand. [CHO isotope experiment](https://pmc.ncbi.nlm.nih.gov/articles/PMC4022241/) · [Human DERA experiment](https://pubmed.ncbi.nlm.nih.gov/25229427/)
- Even with pyruvate carboxylase closed, the model supplies 20 mitochondrial oxaloacetate via reverse OAADC. This modeled CO₂ fixation consumes no ATP. The FAHD1 experiment demonstrated oxaloacetate decarboxylation. The reverse flux requires independent thermodynamic and physiological support. [FAHD1 biochemical assay](https://pmc.ncbi.nlm.nih.gov/articles/PMC4358102/)
- Removing all nine vitamin/choline/inositol inputs together preserves maximal biomass in this synthetic medium. Several corresponding whole-molecule demands are zero in the glucose challenge. A steady-state catalytic cofactor can cycle without net synthesis unless the biomass or other constraints require dilution or loss. Vitamin-withdrawal growth requires particular care under this biomass representation.

## Gene-dependency benchmark

We tested all 2,934 modeled genes individually in the corrected generic model at WT U1, days 2–4. The objective was generic biomass, with measured exchange lower bounds, the four small prescribed sinks, six inorganic exchanges and ATP maintenance ≥8.5. The reference growth was 0.01807262 h⁻¹. COBRApy evaluated each AND/OR gene rule. A reaction was disabled only if its rule failed after deletion. When an optimal reference solution survives a deletion, it certifies the original maximum. Other deletions were reoptimized. An infeasible knockout scores as zero growth and is distinguished in the status column.

The independent screen used positive depletion calls and library members with a uniquely mappable single-target gene symbol. The mapping uses the hamster NCBI, ortholog and repository alias tables. Multi-target guides were excluded. The 1,962-gene evaluation universe includes 365 screen hits. At <10% residual growth, the model calls 114 of those 365 and 66 additional library genes. Using <90% calls 122 hits and 81 additional genes. These are growth predictions in one batch medium versus a pooled fitness experiment under different conditions. The comparison notebook's union of genes linked to essential reactions uses a different prediction rule, especially for isoenzymes. [Original CHO screen](https://pmc.ncbi.nlm.nih.gov/articles/PMC8687118/) · [Boolean deletion results](gene_deletions.tsv) · [Confusion counts](gene_benchmark.tsv)

## Reproduce and inspect

Run from this directory with Python, NumPy, SciPy and COBRApy. For the joint redox screen generate the structural table first.

```sh
python -B audit_phenotypes.py
python -B audit_essentiality.py
python -B anoxic_redox.py
```

[Task optima](tasks.tsv) · [Active reactions in task witnesses](pfba_witnesses.tsv) · [Selected central fluxes](selected_fluxes.tsv) · [Anoxic ATP optima](anoxic_redox.tsv) · [Anoxic reaction and exchange vectors](anoxic_witnesses.tsv)
