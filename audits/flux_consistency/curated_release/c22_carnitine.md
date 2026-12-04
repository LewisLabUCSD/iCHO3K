# C22 n-6 carnitine shuttles and sealed proton production

The previous generic release (Git revision `85d6711`) assigned adrenoyl-CoA (22:4 n-6) and n-6 docosapentaenoyl-CoA (22:5 n-6) to the same acylcarnitine. The shuttle could consequently add or remove a double bond without a redox reaction. The curation gives the esters separate pools in the cytosol, mitochondrion and endoplasmic reticulum (ER). The two formulas differ by the two hydrogens expected for the additional double bond. [Native Recon3D reaction records](../../../Data/Reconciliation/models/Recon3D_301.mat)

| Acyl chain | Ester and formula | Cytosolic / mitochondrial / ER transferases | Mitochondrial / ER exchange with cytosolic carnitine |
| --- | --- | --- | --- |
| 22:4 n-6 | `adrncrn`, C₂₉H₄₉NO₄ | `ADRNCPT1`, `ADRNCPT2`, `HMR_2897` | `HMR_2760`, `HMR_2896` |
| 22:5 n-6 | `dcsptn1crn`, C₂₉H₄₇NO₄ | `DCSPTN1CPT1`, `DCSPTN1CPT2`, `HMR_2899` | `HMR_2764`, `HMR_2898` |

## Flux controls

| Test | Previous generic model | Both curated releases |
| --- | --- | --- |
| Maximum single proton drain with all native boundaries sealed | Eight of nine compartments reached the imposed cap of 1,000. The mitochondrial intermembrane space already gave zero. | Zero in all nine compartments. |
| Delivery of one cytosolic acyl-CoA unit to mitochondrial or ER acyl-CoA of the same species | One unit in all four cases | One unit in all four cases. Removing the matching exchanger reduced each to zero. |
| Acyl-CoA delivery with the other C22 species as the product | One unit in both directions and both destinations | Zero in all four cases |
| Direct ester transport with organellar free carnitine withheld | `ADRNCRNt` allowed one unit of 22:5 ester into mitochondria. The 22:4 ester had no model pool. | Zero for both esters and both destinations. Supplying one unit of free carnitine restored one unit of transport in every case. |

For the proton assay, each whole model has every native boundary closed. A single temporary demand removes a proton in one compartment per optimization. The reported 1,000 was the diagnostic cap. A flux of 1,000 indicates that the former network could sustain artificial proton output up to that cap. [Compartment results](c22_carnitine.tsv)

The shuttle assays use copies of the native transfer and exchange reactions with their release bounds. Their input cap is one. The acyl-CoA delivery test recycles CoA at both ends and allows the carbon chain to move using the endogenous carnitine cycle. The direct transport test supplies the acylcarnitine ester and varies the availability of free carnitine on the receiving side. Isolating the shuttle makes the reciprocal substrate tests interpretable even when the whole network contains legitimate fatty-acid remodeling pathways. Maximum fluxes are capacities under these specified inputs. [Complete test definitions](c22_carnitine.py)

## Biological interpretation

Mammalian mitochondrial carrier experiments measured exchange between acylcarnitine and free carnitine. Purified rat carriers also supported slower uniport in vitro. Removing the old unrestricted `ADRNCRNt` reflects its species mismatch and lack of a CHO-specific capacity estimate for uncoupled C22 transport. [Mitochondrial exchange kinetics](https://pubmed.ncbi.nlm.nih.gov/8305461/) · [Rat carrier uniport measurements](https://pubmed.ncbi.nlm.nih.gov/1932043/)

Rat liver microsomal experiments measured palmitoylcarnitine and free-carnitine transport and detected luminal palmitoyl-CoA formation. The specific C22 substrates, transporter identity, 1:1 coupling and capacity of these ER reactions remain extrapolations for CHO. [Rat microsomal transport experiments](https://pubmed.ncbi.nlm.nih.gov/15009207/)

GLPK and Gurobi produced identical results across 79 solved objectives. Four historical ester tests have no C22:4 ester pool to test.

To regenerate the table from the repository root, run `python audits/flux_consistency/curated_release/c22_carnitine.py` with COBRApy, GLPK and the Git history available. Section 3 of the computational tests notebook runs the same curated-model checks for both releases.
