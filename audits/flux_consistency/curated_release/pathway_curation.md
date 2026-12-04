# Carnosine, mitochondrial oxaloacetate and folate curation

The [assay table](pathway_curation.tsv) records the maximum flux through each diagnostic reaction in the generic and producer parents after each workbook change. The baseline is the C22-corrected release. Each subsequent stage includes the preceding edits. The [WT and ZeLa growth benchmark](pathway_growth.tsv) uses the Section 5 biomass objective, measured exchanges and ATP maintenance for each stage.

## 2. Carnosine and homocarnosine

The original model assigned the same hamster gene, `100765077`, to two ATP couplings for carnosine synthesis. The purified chicken enzyme released one ADP per carnosine formed. Purified recombinant mouse and human enzymes made both carnosine and homocarnosine, with substantially higher catalytic efficiency toward β-alanine than toward GABA. This supports one ADP-forming reaction for each product. Their relative flux in cultured CHO cells remains unmeasured in these tests. [Drozak et al., 2010](https://pubmed.ncbi.nlm.nih.gov/20097752/)

We retained `CARNS1` for β-alanine + histidine → carnosine, removed its AMP-forming alternative `r0283`, and changed `r0465` (GABA + histidine → homocarnosine) to release ADP and phosphate. In an isolated model containing just the annotated synthases, each assay supplies one unit of amino acid precursor, histidine and ATP and allows either ADP + phosphate or AMP + pyrophosphate to leave. The table shows maximum dipeptide output for these two choices.

| Product | Baseline with ADP / AMP outlets | After curation with ADP / AMP outlets |
|---|---:|---:|
| Carnosine | 1 / 1 | 1 / 0 |
| Homocarnosine | 0 / 1 | 1 / 0 |

Withholding ATP reduced both outputs to zero. In each whole parent, adding one unit of histidine uptake and one unit of the corresponding precursor uptake supported one unit of each dipeptide when tested separately. Removing histidine uptake reduced synthesis to zero. The equal maxima reflect equal imposed substrate supplies. Inferring relative turnover would require substrate concentrations and enzyme kinetics in the cells.

## 3. Pyruvate carboxylase bypass

Mitochondrial `PCm` uses ATP and bicarbonate to carboxylate pyruvate. The reversible `OAADC` entry allowed direct carboxylation with CO₂ and no ATP. Purified mammalian FAHD1 catalyzed oxaloacetate decarboxylation, and FAHD1 knockout increased tissue oxaloacetate in mice. We retained the assigned hamster gene `100766004` and restricted `OAADC` to oxaloacetate → pyruvate + CO₂. This direction uses the published mammalian enzyme evidence. Direct flux in either CHO line has not been measured here. [Pircher et al., 2015](https://pubmed.ncbi.nlm.nih.gov/25575590/)

The two-reaction test supplies pyruvate and CO₂ with no ATP source. Oxaloacetate capacity fell from one to zero when reverse `OAADC` was closed. Both parents retained unit capacity for ATP-dependent pyruvate carboxylation through `PCm` and for forward decarboxylation through `OAADC`. The whole-parent test maximizes a mitochondrial oxaloacetate drain with glucose uptake limited to 10 mmol/gDW/h. An additional run knocks out `PCm` to expose alternative routes. The intact parents supported 20 mmol/gDW/h both before and after the edit. Removing `PCm` still allowed 20 with reversible `OAADC`, falling to 10.00557 after the direction change.

In one stage-3 pFBA solution with `PCm` closed, malate dehydrogenase (`MDHm`) supplied the entire residual demand. Its malate came from succinate via succinate dehydrogenase and fumarase. Glucose carbon reached succinate by a longer route involving decanoate ω-oxidation and peroxisomal β-oxidation of the resulting dicarboxylate to succinyl-CoA. Closing the terminal peroxisomal step (`FAOXC6DCC4DCx`) reduced the maximum to 1.24709. Closing only the mitochondrial succinyl-CoA transport reaction (`HMR_7757`) reduced it to 9.70570. The solution also used reverse cytosolic dihydrofolate reductase paired with forward mitochondrial `DHFRx`. Blocking reverse cytosolic `DHFR` preserved the optimum, demonstrating alternative redox routes. Rat liver isotope tracing supports anaplerosis with *supplied* dodecanedioate. The rate of a glucose-to-dicarboxylate detour in CHO culture remains unknown. [Full flux solution and single-reaction controls](pathway_oaa_witness.tsv) · [Jin et al., 2015](https://pubmed.ncbi.nlm.nih.gov/26070565/)

## 4. Formyl and formimino transfer

Formiminoglutamate (FIGLU) and N-formylglutamate have different elemental compositions. In the physiological histidine pathway, `GluForTx` transfers the formimino group from FIGLU to THF and releases glutamate. `FTCD` converts 5-formimino-THF into 5,10-methenyl-THF and releases ammonium. The old `HMR_9726` coupled 5-**formyl**-THF to production of **formimino**glutamate. Together these reactions could produce one ammonium per 5-formyl-THF while returning its folate scaffold as methenyl-THF with all seven of its nitrogen atoms intact. In these diagnostic tests, protons can enter and methenyl-THF and ammonium can leave. Glutamate and THF recycle internally. [FTCD structure and mechanism](https://pmc.ncbi.nlm.nih.gov/articles/PMC514939/)

Pig-liver formiminotransferase also catalyzes slow formyl transfer. The measured maximum activity was approximately 0.03% of its formimino-transfer activity in that preparation. The curated workbook retains `HMR_9726` as cytosolic transfer from 5-formyl-THF to glutamate, yielding **N-formylglutamate**, THF and H⁺. We corrected the formula of `Nforglu_c` to C₆H₇NO₅ at charge −2 and removed the cross-compartment duplicate `GAUGE-R03189`. The source audit checks the equation, formula, charge, gene, and absence of another reaction or boundary for this product. [Pig-liver enzyme assays](https://pubmed.ncbi.nlm.nih.gov/6883161/) · [Rhea reaction and participant formulas](https://www.rhea-db.org/rhea/23240)

One unit of 5-formyl-THF and one unit of glutamate support one unit of N-formylglutamate when a diagnostic sink accepts that product. Withhold either substrate, or close that sink, and the rate falls to zero. The source has no downstream consumer, so blocked-reaction pruning omits `HMR_9726` from the release. The corrected parents eliminate the spurious ammonium output while preserving two independent positive controls. FIGLU + THF still yields glutamate, methenyl-THF and ammonium through the two FTCD activities. Deleting either activity stops that conversion. ATP-dependent `FTHFCL` still converts 5-formyl-THF to methenyl-THF. Determining flux through the weak formyltransferase activity in CHO would require cell-specific measurements.

## Expression in the measured cell lines

The repository's 43 transcriptomes cover 17 WT and 26 ZeLa samples. The table counts samples with a reported value above zero and gives the median across **all** samples of that line, including zeros. These measurements provide cell-line context for the hamster gene assignments. The absence of detectable `Ftcd` RNA in all 43 samples limits the evidence for either FTCD activity in these cultures. Inferring reaction direction or flux requires biochemical and metabolic measurements. [TPM matrix](../../../Data/ZeLa%20Data/zela_transcriptomics_data_tpm.tsv) · [Sample mapping and calculation](../../../Python/Computational%20Tests.ipynb#tSNE)

| Gene | Reactions | WT above zero | WT median TPM | ZeLa above zero | ZeLa median TPM |
|---|---|---:|---:|---:|---:|
| Carns1 | CARNS1, r0465 | 13/17 | 0.25 | 21/26 | 0.48 |
| Fahd1 | OAADC | 17/17 | 6.97 | 26/26 | 5.67 |
| Pc | PCm | 17/17 | 17.34 | 26/26 | 14.71 |
| Ftcd | GluForTx, FTCD, HMR_9726 (source) | 0/17 | 0.00 | 0/26 | 0.00 |
| Mthfs | FTHFCL | 17/17 | 25.44 | 26/26 | 26.30 |

### Growth sensitivity to FTCD

We disabled hamster gene `100754097` in memory, closing both `GluForTx` and `FTCD`. The 48 simulations retained the 8.5 mmol/gDW/h ATP maintenance floor. Both the intact and perturbed models supported growth in 19 intervals under measured bounds and 16 after the interval-medium retry. Thirteen intervals remained infeasible. Maximum growth fell by more than 10⁻⁶ h⁻¹ in 19 of the 35 feasible intervals. The largest absolute effect was ZeLa U5, P2–P4, where predicted growth decreased from 0.0119641 to 0.0111023 h⁻¹ (7.2%). The observed rate was 0.0363406 h⁻¹. GLPK independently reproduced both Gurobi optima for this interval within 10⁻¹² h⁻¹. [Knockout predictions by interval](pathway_ftcd_growth.tsv) · [Intact predictions by stage and interval](pathway_growth.tsv)

| Culture and constraint set | Intervals with lower predicted growth | Affected batches and intervals |
|---|---:|---|
| WT, measured | 7 of 7 feasible | U1 P2–P4, P4–P6 and P6–P8. U2 and U3 P2–P4 and P4–P6. |
| ZeLa, measured | 7 of 12 feasible | U4 and U5 P2–P4 and P4–P6. U6, U7 and U8 P4–P6. |
| WT, interval-medium retry | 0 of 8 feasible | None |
| ZeLa, interval-medium retry | 5 of 8 feasible | U4 through U8 P6–P8, each lower by 0.00007563 h⁻¹. |

Among measured-bound intervals with nonnegative observed growth, the mean absolute error changed from 0.005800 to 0.005681 h⁻¹ for WT (6 observations) and from 0.011281 to 0.011289 h⁻¹ for ZeLa (12 observations). The zero-TPM result motivates testing an expression-constrained interpretation of the released model. Whether either culture retained FTCD protein or activity requires independent evidence.

## Reproduction

Run from the repository root using the project Python environment. The first command tests both current parents and the source workbook. The replay script reconstructs the four recorded JSON stages for comparison. Run the [WT and ZeLa growth benchmark](pathway_growth.py) on those stages with the same `--stage`, `--model-dir` and `--output` arguments. The [Section 5 benchmark](section5_pfba.md) describes the culture-media constraints and growth comparisons. The `--knockout-gene` option tests a hypothetical gene knockout in memory and records the gene ID in the output.

```sh
python audits/flux_consistency/curated_release/pathway_curation.py --stage folate --output /tmp/icho-final-pathways.tsv
python audits/flux_consistency/curated_release/pathway_growth.py --stage folate --knockout-gene 100754097 --output /tmp/icho-ftcd-knockout.tsv
python audits/flux_consistency/curated_release/replay_pathway_stages.py --output /tmp/icho-pathway-stages
for stage in baseline carnosine oaadc folate; do
  python audits/flux_consistency/curated_release/pathway_curation.py \
    --stage "$stage" --model-dir "/tmp/icho-pathway-stages/$stage" \
    --output "/tmp/icho-pathway-$stage.tsv"
done
```

To regenerate the archived stage-3 pFBA witness, add `--solver gurobi --oaa-witness /tmp/icho-oaa-witness.tsv` to the stage-3 command. GLPK was used for the four-stage capacity table. Equally parsimonious solutions can differ in their internal fluxes.

The whole-parent challenges allow secretion through native boundaries and uptake of glucose, O₂, water, protons, bicarbonate, ammonium, sulfate and phosphate. Only the dipeptide challenges supply the additional amino acids specified above. Isolated controls use the parent reaction equations and bounds with only the listed diagnostic feeds and drains. All optimizations run independently with zero compulsory growth or ATP maintenance. The workbook-only positive control introduces its named product sink for the duration of that calculation.
