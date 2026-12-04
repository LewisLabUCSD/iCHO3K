# Fatty-acid pool controls and remaining omega-3 peroxide error

## Myristate still enters lipid synthesis

The retired `ARTFR13` converted one cytosolic myristoyl-CoA (C14:0) to 0.875 molecules of class-1 acyl-CoA and 0.125 free mitochondrial CoA. The C16:0-equivalent class was recoverable as palmitoyl-CoA. This retained the acyl carbon count and added 0.25 electron pairs per myristoyl-CoA. Across the 33 original `ARTFR` rows, this was the sole forward reaction with a positive electron-pair balance when the pool was represented by palmitoyl-CoA. The remaining class conversions include coarse-grained sinks of reducing equivalents, so their fluxes require caution when interpreting lipid composition. iCHO1766 also treated R-group synthesis as model bookkeeping and used a separate representation of lipid biomass. [CHO reconstruction methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5132346/)

The rebuilt network can activate extracellular C14:0, elongate myristoyl-CoA with malonyl-CoA and NADPH through `FAS160COA`, and feed palmitoyl-CoA to class 1 through `ARTFR11`. To trace this particular route, the test fixes competing sources and uses of extracellular myristate, cytosolic myristoyl-CoA, palmitoyl-CoA and class-1 acyl-CoA at zero. Glucose supplies energy and elongation substrates. A temporary drain removes the C16-equivalent fatty acid and returns CoA. At unit C14 uptake, all three steps and the drain carry 1. With C14 uptake closed, or with elongation blocked, the drain carries zero. These numbers measure capacity under the stated constraints. Mammalian elongase experiments support two-carbon extension of C12–C16 substrates. [Route-specific model controls](c14_pool_controls.tsv) · [Mouse elongase experiments](https://pubmed.ncbi.nlm.nih.gov/11567032/)

## Peroxide yield on seven omega-3 substrates

Each test supplies one organic substrate at up to 1 mmol gDW⁻¹ h⁻¹. Water, protons and oxygen can enter. CO₂, bicarbonate and peroxide can leave. All other native boundaries are closed, and ATP maintenance has no imposed minimum. For a free fatty acid with *n* carbons and *d* double bonds, complete carbon oxidation supplies 3*n* − 2 − *d* electron pairs. Oxygen reduction to H₂O₂ consumes one pair per molecule. Both releases have the same matrix and bounds in these tests. [All 35 optimizations](n3_peroxide.tsv)

| Fatty acid | Electron-pair ceiling | Maximum H₂O₂ | Maximum with both candidate ligases blocked |
| --- | ---: | ---: | ---: |
| Alpha-linolenate, 18:3 | 49 | 49.084 | 45.943 |
| Stearidonate, 18:4 | 48 | 49.157 | 46.016 |
| EPA, 20:5 | 53 | 54.157 | 51.016 |
| Omega-3 DPA, 22:5 | 59 | 59.873 | 56.732 |
| DHA, 22:6 | 58 | 58.873 | 55.732 |
| Omega-3 24:5 | 65 | 65.589 | 62.448 |
| Omega-3 24:6 | 64 | 64.589 | 61.448 |

Blocking the entire R-group synthesis subsystem leaves these seven maxima unchanged. The cytosolic `r1254` and ER `r1253` reactions each activate stearidonate (C18:4) to **stearoyl-CoA (C18:0)**. They consume eight protons, have a charge residual of −8 and provide no electrons for saturating four double bonds. Blocking either reaction alone preserves the seven maxima. Blocking both brings every yield below its ceiling. The correct acyl-CoA product is **stearidonoyl-CoA (C18:4)**. The releases already encode this product in `FACOAL184` (cytosol) and `HMR_2982` (ER). The legacy duplicates, the surviving enzymes' directionality and their gene assignments are candidates for the next review. [IUBMB ligase reaction](https://iubmb.qmul.ac.uk/enzyme/EC6/2/1/3.html) · [Stearidonate activation in Human-GEM](https://metabolicatlas.org/explore/Human-GEM/gem-browser/reaction/MAR02982)

Run `python -B audits/flux_consistency/curated_release/n3_peroxide.py` from the checkout to regenerate both tables. The gene and compartment implications of a future ligase edit require their own review. All ligase and whole-pool closures here are diagnostic.
