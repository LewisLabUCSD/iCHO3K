# Stearidonate activation, omega-3 peroxide yields and fatty-acid pool controls

## Myristate still enters lipid synthesis

The retired `ARTFR13` converted one cytosolic myristoyl-CoA (C14:0) to 0.875 molecules of class-1 acyl-CoA and 0.125 free mitochondrial CoA. The C16:0-equivalent class was recoverable as palmitoyl-CoA. This retained the acyl carbon count and added 0.25 electron pairs per myristoyl-CoA. Across the 33 original `ARTFR` rows, this was the sole forward reaction with a positive electron-pair balance when the pool was represented by palmitoyl-CoA. The remaining class conversions include coarse-grained sinks of reducing equivalents, so their fluxes require caution when interpreting lipid composition. iCHO1766 also treated R-group synthesis as model bookkeeping and used a separate representation of lipid biomass. [CHO reconstruction methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5132346/)

The rebuilt network can activate extracellular C14:0, elongate myristoyl-CoA with malonyl-CoA and NADPH through `FAS160COA`, and feed palmitoyl-CoA to class 1 through `ARTFR11`. To trace this particular route, the test fixes competing sources and uses of extracellular myristate, cytosolic myristoyl-CoA, palmitoyl-CoA and class-1 acyl-CoA at zero. Glucose supplies energy and elongation substrates. A temporary drain removes the C16-equivalent fatty acid and returns CoA. At unit C14 uptake, all three steps and the drain carry 1. With C14 uptake closed, or with elongation blocked, the drain carries zero. These numbers measure capacity under the stated constraints. Mammalian elongase experiments support two-carbon extension of C12–C16 substrates. [Route-specific model controls](c14_pool_controls.tsv) · [Mouse elongase experiments](https://pubmed.ncbi.nlm.nih.gov/11567032/)

## Peroxide yield on seven omega-3 substrates

Each test supplies one organic substrate at up to 1 mmol gDW⁻¹ h⁻¹. Water, protons and oxygen can enter. CO₂, bicarbonate and peroxide can leave. All other native boundaries are closed, and ATP maintenance has no imposed minimum. For a free fatty acid with *n* carbons and *d* double bonds, complete carbon oxidation supplies 3*n* − 2 − *d* electron pairs. Oxygen reduction to H₂O₂ consumes one pair per molecule. Both releases have the same matrix and bounds in these tests. An independent calculation starts from the full workbook, applies the builder exclusions and checks all seven yields against the releases. [All 42 optimizations](n3_peroxide.tsv)

| Fatty acid | Electron-pair ceiling | Previous maximum H₂O₂ | Curated maximum H₂O₂ |
| --- | ---: | ---: | ---: |
| Alpha-linolenate, 18:3 | 49 | 49.084 | 45.943 |
| Stearidonate, 18:4 | 48 | 49.157 | 46.016 |
| EPA, 20:5 | 53 | 54.157 | 51.016 |
| Omega-3 DPA, 22:5 | 59 | 59.873 | 56.732 |
| DHA, 22:6 | 58 | 58.873 | 55.732 |
| Omega-3 24:5 | 65 | 65.589 | 62.448 |
| Omega-3 24:6 | 64 | 64.589 | 61.448 |

## Correcting stearidonate activation

In the previous parent (`aecffb4`), `r1254` (cytosol) and `r1253` (ER) each consumed eight protons and converted stearidonate (C18:4) to saturated stearoyl-CoA (C18:0). Each equation had a charge residual of −8 and lacked the eight electrons required for the reduction. Blocking either equation alone left the seven maxima unchanged. Blocking both reproduced the curated yields above. [Paired single- and double-block simulations](n3_peroxide.tsv)

The workbook retires both equations. The existing cytosolic `FACOAL184` and ER `HMR_2982` now operate in the activation direction. In each compartment, stearidonate + CoA + ATP → stearidonoyl-CoA + AMP + pyrophosphate. Both equations balance atoms and charge. The mammalian reconstruction supports this unsaturated product. CHO K2 measurements detected ACSL3 and ACSL4, while substrate-specific contributions, turnover and ER cofactor access in CHO remain uncertain. The source retains the original gene rules with these qualifications. [Mammalian stearidonate activation](https://metabolicatlas.org/explore/Human-GEM/gem-browser/reaction/MAR02982) · [CHO K2 protein measurements](https://pmc.ncbi.nlm.nih.gov/articles/PMC4937419/) · [Mammalian ACSL substrate assays](https://pmc.ncbi.nlm.nih.gov/articles/PMC5408607/) · [ACSL3 membrane topology](https://pubmed.ncbi.nlm.nih.gov/22357706/)

With glucose available for energy and stearidonate uptake capped at one, either retained route supports one unit of EPA export. Closing stearidonate uptake or blocking both retained ligases gives zero. This positive control tests capacity to use the unsaturated substrate. The peroxide maxima measure theoretical yields under the stated boundaries. Determining the actual split between activation routes or peroxide flux in culture requires experimental data. [Routing controls](stearidonate_activation.tsv)

Run `python -B audits/flux_consistency/curated_release/n3_peroxide.py` from a checkout containing revision `aecffb4` to reproduce all three tables.
