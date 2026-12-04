# Minimum correction for the peroxisomal electron sink

One reaction removal is sufficient to stop the reported full glucose oxidation and electron-disposal cycle. Suppressing `HMR_3321` is the clearest one-record intervention because its stored equation loses two electrons and gains two units of net charge. The same audited phenotype is suppressed by removing `RE1519X` alone or raising its lower bound from −1000 to 0.

**To represent the enzyme by its physiological overall reaction, remove both alternate records and add zero reactions.** Keep the existing forward-only `FAOXC101C102x`. The two removals are each needed for this stronger criterion. In an isolated test of the three model entries for this substrate pair, `HMR_3321` oxidizes the fatty acyl-CoA without an electron acceptor. `RE1519X` can independently oxidize it without O₂ when allowed to exchange free flavin with its environment. The enzyme uses FAD as a prosthetic cofactor and transfers the electrons to oxygen, generating hydrogen peroxide. Purified rat liver oxidase has been assayed with the same 4-cis-decenoyl-CoA substrate and 2-trans,4-cis-decadienoyl-CoA product. [Direct substrate–product assay](https://pmc.ncbi.nlm.nih.gov/articles/PMC1133424/) · [Purified oxidase kinetics](https://doi.org/10.1042/bj2900097)

| Record | Forward equation in the released model | Gene rule |
|---|---|---|
| Remove `HMR_3321` | `dece4coa_x → dec24dicoa_x + 2 h_x` | Acox3 or Acox1 |
| Remove `RE1519X` | `dece4coa_x + fad_x ⇌ dec24dicoa_x + fadh2_x` | Acox1 or Acox3 |
| Keep `FAOXC101C102x` | `dece4coa_x + o2_x → dec24dicoa_x + h2o2_x` | Acox1 |

The released GPR of the retained reaction is `100689199` (Acox1). The alternate identifier is `100767060` (Acox3). The rat straight-chain oxidase evidence supports the stored Acox1 assignment for this conversion. Transferring the alternate Acox3 assignment would require evidence of activity on this particular substrate in hamster. Other reactions elsewhere in the release still represent Acox3.

| Maximum flux | Original | Remove HMR_3321 | Remove both |
|---|---:|---:|---:|
| ATP maintenance with glucose and no terminal electron acceptor or reduced-product outlet | 40 | 0 | 0 |
| Sealed network, synthetic peroxisomal FADH₂ electron-supply probe | 1,000 | 0 | 0 |
| ATP maintenance with aerobic glucose | 341.508 | 341.508 | 341.508 |
| ATP maintenance with anaerobic glucose and secretion outlets available | 40 | 26.667 | 26.667 |
| Isolated C10 step, unit substrate supply, no electron acceptor | 1 | 0 | 0 |
| Isolated C10 step, free FAD/FADH₂ exchange, no oxygen | 1 | 1 | 0 |
| Isolated C10 step, oxygen in and peroxide out | 1 | 1 | 1 |

The full-network glucose input bound is 10 mmol gDW⁻¹ h⁻¹. The sealed electron-supply probe is capped at 1,000. The isolated unit conversion tests examine only the three records in the table. Under anoxic conditions with secretion available, the model can discharge reduced products. The remaining ATP maximum in that assay was not validated as a physiological fermentation rate.

From any directory, run `python -B /path/to/test_redox.py` with NumPy and SciPy installed. Each candidate was tested on an in-memory copy of the bounds. Fixing a reaction to zero gives the same feasible space on the remaining columns as physically deleting it. Forty linear programs include soluble-flavin, aerobic, anoxic and sealed controls. [Runnable comparison](test_redox.py) · [All results](results.tsv)
