# Peroxide production with one organic substrate

Correcting `UNK2` and retiring `ARTFR13` reduced maximum peroxide export from 32.151 to 12.000 per glucose and from 193.980 to 72.020 per hexacosanoate. The current source and both releases yield 12.000 and 70.030, respectively. These values measure theoretical capacity under the exchange bounds below. Actual CHO production depends on electron partitioning, antioxidant systems and culture conditions.

## Source changes

**Retain and correct `UNK2`.** The cytosolic glutamine transaminase transfers glutamine's alpha-amino group to the methionine keto acid. Its balanced equation is `2kmb_c + gln_L_c → HC00591_c + met_L_c`, where `HC00591_c` is 2-oxoglutaramate. The separate reaction `UNK3` uses glutamate as the amino donor. The source retains the forward methionine-salvage direction and assigns `Kyat1 or Kyat3` at confidence 2 based on mammalian orthology. Rat liver perfusion supports the substrate pair, and mammalian enzyme studies support the assignment. No direct CHO flux or isoenzyme-specific turnover is inferred. [Rat liver transamination measurements](https://pubmed.ncbi.nlm.nih.gov/2862885/) · [Human GTK enzyme assays](https://pmc.ncbi.nlm.nih.gov/articles/PMC2474740/) · [Mammalian GTL/KYAT3 characterization](https://pmc.ncbi.nlm.nih.gov/articles/PMC4223302/)

In the previous release `UNK2` instead produced glutamate and consumed two extra protons. Adding that equation to glutamine synthetase (`GLNS`) and methionine oxidase (`METOX`) cancelled every organic substrate and produced one peroxide per ATP hydrolyzed without supplying its two electrons.

**Retire `ARTFR13`.** The artificial mapping converted one cytosolic myristoyl-CoA (C14:0) to 0.875 units of a C16-equivalent acyl-CoA pool and 0.125 free mitochondrial CoA. Through `RTOT1` and `ARTPLM1`, the model could recover 0.875 palmitoyl-CoA. This preserved total acyl carbon while generating 0.25 extra electron pairs per C14 molecule processed. The source no longer contains this mapping. Real C14 activation and elongation, the C16 pool entry `ARTFR11` and lipid biomass assembly remain available. The former CHO reconstruction also distinguished artificial R-group bookkeeping from enzymatic fatty-acid metabolism. [Original artificial mapping](https://biggdata.ucsd.edu/universal/reactions/ARTFR13) · [Earlier CHO reconstruction](https://pmc.ncbi.nlm.nih.gov/articles/PMC5132346/)

Neither change adds an ID to the ATP exclusion table. The workbook supplies the corrected `UNK2` and omits `ARTFR13` before the builder applies any exclusions.

## Single-donor tests

The assay closes every boundary, then permits water, oxygen and protons in either direction, secretion of CO₂, bicarbonate and peroxide, and uptake of one organic donor capped at 1 mmol gDW⁻¹ h⁻¹. The ATP-maintenance floor is zero for this theoretical yield test. Complete oxidation supplies 24 electrons per glucose or 152 per C26:0 molecule. Reduction of oxygen to one H₂O₂ consumes two electrons. The corresponding limits are 12 and 76, respectively. Section 5 of the computational notebook uses the culture-specific medium and its nonzero ATP demand in a separate growth experiment.

| Model or diagnostic intervention | H₂O₂ per glucose | H₂O₂ per C26:0 |
| --- | ---: | ---: |
| `74ce1d3`, with the two historical donor-free bypasses blocked | 34.151 | 206.980 |
| `fbe8da8`, immediately before these edits | 32.151 | 193.980 |
| Same model with only the balanced `UNK2` equation | 12.348 | 73.736 |
| Same model with only `ARTFR13` closed | 32.151 | 185.930 |
| Both edits in `fbe8da8` and the ensuing release (`aecffb4`) | 12.000 | 72.020 |
| Current full-workbook build and both unblocked releases | 12.000 | 70.030 |

The source and released networks also satisfy the electron-pair bounds on acetate, myristate, palmitate and stearate, and retain zero donor-free peroxide. The glucose maximum reaches its theoretical ceiling in this assay with no growth requirement. The later correction to the direction of `OAADC` lowered the maximum for hexacosanoate. Seven omega-3 donors also support positive peroxide production within their respective ceilings. [Pyruvate carboxylase bypass](pathway_curation.md) · [Omega-3 donor stress test](n3_peroxide.md)

Run `python -B audits/flux_consistency/curated_release/peroxide_yield.py` from a Git checkout containing `74ce1d3`, `fbe8da8` and `aecffb4`. The script recomputes the individual interventions and checks their combined effect against the first release that carried both edits. Rows ending in `_recorded` preserve the workbook and producer results archived at that revision. The current test independently compares the full workbook with both released models for every donor. [Numerical results for every donor](peroxide_yield.tsv) · [Fatty-acid pathway controls](fatty_acid_controls.tsv)
