# Six C22:4 n−6 equations and fatty-acid family controls

The six flagged reactions have an explicit C₂H₁₀ residual. Each accepts a one-metabolite substitution that balances every annotated element and the net charge. The replacements already occur in all required compartments. Existing C24:1 reactions also use CE5156 and CE5157 for their actual chemistry, so globally changing either metabolite would damage those reactions.

| Reaction | Current metabolite | Proposed metabolite | Role |
|---|---|---|---|
| FAE224 | CE5156_r | CE4833_r | Product of arachidonoyl-CoA condensation with malonyl-CoA |
| HACD224 | CE5157_r | CE4831_r | Hydroxyacyl substrate for ER dehydration |
| 3HAD224n6m | CE5157_m | CE4831_m | Hydroxyacyl product of enoyl-CoA hydration |
| 3HAD224n6p | CE5157_x | CE4831_x | Hydroxyacyl product of enoyl-CoA hydration |
| ACACT224n6m | CE5156_m | CE4833_m | Oxoacyl substrate for thiolysis to arachidonoyl-CoA and acetyl-CoA |
| ACACT224n6p | CE5156_x | CE4833_x | Oxoacyl substrate for thiolysis to arachidonoyl-CoA and acetyl-CoA |

CE4833 is 3-oxo-(7Z,10Z,13Z,16Z)-docosatetraenoyl-CoA (C43H64N7O18P3S, charge −4). CE4831 is its 3S-hydroxy counterpart (C43H66N7O18P3S, charge −4). Both retain the n−6 double-bond positions. Mammalian hepatocyte elongation and retroconversion studies support the overall arachidonate/adrenate interconversion. The experiments do not assign every compartmental GPR in this hamster model. [Arachidonate elongation in primary rat hepatocytes](https://pmc.ncbi.nlm.nih.gov/articles/PMC2431109/) · [Adrenate and DHA retroconversion in isolated liver cells](https://www.sciencedirect.com/science/article/pii/0005276086901657)

**What existing reactions cover.** The corrected ER stoichiometric columns exactly duplicate RE3151R and RE3153R, with the same signed bounds and different GPRs. RE3152R supplies the intervening reductase step, and TECR224 reduces the trans enoyl intermediate to adrenoyl-CoA. Existing lumped FAOXC2242046m and FAOXC2242046x supply net adrenoyl-CoA to arachidonoyl-CoA shortening. These routes explain the positive arachidonate/adrenate controls even when all six flagged reactions are omitted. Merging IDs with equivalent columns would require preserving the underlying gene evidence and accounting for callers that use the original IDs.

**What the six edits achieve.** Correcting all six, or omitting all six, drops the glucose-only maxima for α-linolenate (ALA), EPA, DHA, arachidonate and adrenate to zero. With 1 unit of exogenous ALA the models produce up to 1 unit of EPA or DHA. With 1 unit of exogenous arachidonate they produce up to 1 unit of adrenate. Each maximum is a separate solve. [All precursor results](precursor_tests.tsv)

## Independent fatty-acid family errors

When linoleate is the only fatty-acid input, both six-reaction alternatives still produce 1 unit of ALA, EPA or DHA per unit supplied. Native mammalian cells preserve omega-family identity in routine elongation and shortening. Introducing a nematode omega-3 desaturase into mice experimentally enables n−6 to n−3 conversion. [Primary transgenic experiment](https://pubmed.ncbi.nlm.nih.gov/14765186/)

- **ER esterification.** r1169 esterifies γ-linolenoyl-CoA (n−6) to `HC02025_r`, defined as cholesteryl ALA. Hydrolysis by r1181 then releases α-linolenate (n−3). Substituting `lnlncacoa_r` in r1169 restores family identity. The neighboring r1170/r1182 pair handles the γ ester. Conversely, r1259 activates α-linolenate to γ-linolenoyl-CoA. Its expected product is `lnlncacoa_r`.
- **C22:5 shortening.** Both FAOXC2252053x and FAOXC2252053m consume `dcsptn1coa` (C22:5 Δ4,7,10,13,16, n−6) to make EPA (n−3). The expected n−3 precursor is `clpndcoa` (clupanodonyl-CoA, C22:5 n−3), already present in each compartment. Independent review of the mitochondrial reaction's oxygen/peroxide coupling is warranted. Substituting r1169 and FAOXC2252053x alone prevents glucose-only and linoleate-fed omega-3 synthesis in the original release. It leaves arachidonate and adrenate synthesis from glucose at 1.754 and 1.635 and leaves all six elemental residuals intact.
- **Corrected n−6 intermediates are also used by misassigned DHA reactions.** In mitochondria and peroxisomes, 3HAD226n3m/p and ACACT226n3m/p attach named n−3 substrates/products to n−6 CE4831/CE4833. For example, corrected 3HAD224n6p can feed 3HDH226n3p followed by ACACT226n3p, connecting adrenoyl-CoA to EPA. Closing the two pairs gives a way to diagnose this route. Detailed curation of DHA breakdown should include the processing of its conjugated 2,4-dienoyl-CoA intermediate. Existing FAOXC226205x supplies lumped DHA-to-EPA retroconversion.
- **Reverse-family transfer at C24.** RE3154C, RE3154R and RE3155R assign the 3S-hydroxy-C24:4 n−3 intermediate CE4849 (Δ12,15,18,21) to n−6 chemistry (Δ9,12,15,18). A feasible ALA-to-arachidonate solution passes through RE3155R. The balance of elemental formulae is blind to this change of double-bond positions.

The two extended diagnostic arms in the results table use four corrected substrate/product identities and simultaneous temporary closures of the four DHA entries. In the first arm, native n−6 precursors give zero ALA, EPA and DHA, while ALA still supplies arachidonate and adrenate at 1 each. The last arm also closes the three C24 entries. All cross-family maxima in that panel then fall to zero, while normal within-family synthesis and DHA-to-EPA retroconversion remain available. These grouped perturbations locate independently testable failures. They do not establish a unique minimum for family specificity or justify permanent removal of all the listed activities.

## Validation of the implemented omega-family repair

The before/after table compares the generic release immediately after the six C22:4 substitutions and oxidase repair with the subsequent family-specific curation on `codex_curation`. Each row maximizes one cytosolic product. The medium permits glucose uptake of 10 mmol/gDW/h and, when specified, one fatty-acid precursor at up to 1 mmol/gDW/h. The remaining permitted inputs are inorganic. Before the family repair, 105 of 112 cross-family pairs had positive capacity. After the repair all 112 were zero. All 113 within-family maxima agreed within 10⁻⁷ mmol/gDW/h, including the 15 uptake controls. All 15 glucose-only product demands were zero in both versions. The permanent release checks cover both biomass variants. [240 paired maxima](step_one_capacities.tsv) · [Release regression tests](../../../../Python/Computational%20Tests.ipynb)

## Reproduce

Run `python -B audits/flux_consistency/minimal_changes/lipid/check_lipid_edits.py` from the repository root with NumPy and SciPy. Each in-memory model uses the capped glucose and inorganic medium defined in the original phenotype audit. The optional fatty-acid uptake has a maximum of 1, all other organic inputs besides glucose are closed and the optimum is measured with an individual cytosolic demand. The TSV reports all 288 individual tests. Activity tolerance is 10⁻⁷. [Script](check_lipid_edits.py)
