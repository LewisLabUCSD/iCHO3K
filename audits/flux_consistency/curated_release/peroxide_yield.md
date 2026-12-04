# Peroxide production with one organic substrate

The curated workbook produces zero peroxide with inorganic inputs alone. A second assay found excessive peroxide yields when glucose or hexacosanoate supplied energy. Uptake was capped at 1 mmol/gDW/h for a single organic substrate. All other exchanges, sinks and demands were closed except for water, protons and oxygen in either direction and outward carbon dioxide, bicarbonate and peroxide. Ammonium, sulfur compounds and additional organic electron donors could not enter. The historical comparison uses the generic model from revision `74ce1d3` with its two known donor-free bypasses, `ACOAD183n3p` and `HMR_3316`, clamped.

Complete oxidation of glucose to carbon dioxide supplies 24 electrons. A C26:0 fatty acid supplies 152. Oxygen reduction to H₂O₂ takes two electrons per molecule, giving reference upper yields of 12 and 76 for these substrates. Respiration or partial oxidation can lower the attainable yield. Exporting CO₂ versus bicarbonate leaves the carbon oxidation state unchanged.

| Model or diagnostic intervention | H₂O₂ per glucose | H₂O₂ per C26:0 |
| --- | ---: | ---: |
| Historical release with both donor-free bypasses closed | 34.151 | 206.980 |
| Curated source and both unblocked releases | 32.151 | 193.980 |
| Curated source with balanced `UNK2` transamination in memory | 12.348 | 73.736 |
| Curated source with `UNK2` and `ARTFR13` clamped in memory | 12.000 | 72.020 |

Three cytosolic reactions form a short route to the excessive yield. In one parsimonious glucose solution all three carry 32.15075 mmol/gDW/h. The six incoming carbons leave as inorganic carbon.

| Reaction | Equation |
| --- | --- |
| `UNK2` | 2-keto-4-methylthiobutyrate + glutamine + 2 H⁺ → glutamate + methionine |
| `GLNS` | ATP + glutamate + ammonium → ADP + glutamine + H⁺ + phosphate |
| `METOX` | H₂O + methionine + O₂ → 2-keto-4-methylthiobutyrate + H₂O₂ + ammonium |
| **Sum** | **ATP + H⁺ + H₂O + O₂ → ADP + phosphate + H₂O₂** |

`UNK2` has a charge residual of −2 (products minus reactants). Replacing glutamate by 2-oxoglutaramate (`HC00591_c`) and removing the two protons balances the glutamine transamination equation. The source already represents the distinct glutamate-donor transamination as `UNK3`. Recombinant human glutamine transaminase K accepts the methionine keto acid, and mammalian glutamine transamination yields 2-oxoglutaramate. The CHO gene assignment and compartment merit review. [Human enzyme assays](https://pmc.ncbi.nlm.nih.gov/articles/PMC2474740/) · [2-oxoglutaramate biochemistry](https://pmc.ncbi.nlm.nih.gov/articles/PMC3412270/)

After blocking `UNK2`, a second glucose solution still yields 12.34783. Its artificial lipid reactions `ARTFR13`, `RTOT1` and `ARTPLM1` together convert one myristoyl-CoA into 0.875 palmitoyl-CoA and 0.125 free CoA. This preserves total acyl carbon but produces 0.25 extra electron pairs per myristoyl unit. At the observed `ARTFR13` flux of 1.39130, this accounts for the excess of 0.34783. Closing `ARTFR13` with `UNK2` removes this excess in the glucose assay. Pool bookkeeping and the role of these reactions in biomass assembly need review before a production change.

Run `python -B audits/flux_consistency/curated_release/peroxide_yield.py` from a Git checkout with revision `74ce1d3` available. This runs the historical comparison, current full-workbook assays using the active builder exclusions, and both released JSON models. The candidate transamination equation and closures exist only in these diagnostic simulations. [Numerical results](peroxide_yield.tsv) · [Donor-free and fatty-acid controls](fatty_acid_controls.tsv)
