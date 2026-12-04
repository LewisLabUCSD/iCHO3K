# Minimum changes for the electron sink and glucose-to-omega-3 defects

**Result.** On iCHO3K commit `65b6e10`, three reaction records suffice to eliminate both reported behaviors. Among the eight originally flagged records, no intervention confined to one or two can pass the four flux tests. The least disruptive three-record candidate we tested removes one equation, edits two others in place, and adds no reactions or metabolites. The source workbook, builder and released models were left intact for review.

## Proposed three-record change

| Action | Reaction | Precise change and rationale |
|---|---|---|
| Remove | `HMR_3321` | This equation oxidizes 4-cis-decenoyl-CoA and releases two protons without transferring its electrons to an acceptor. The release already represents the oxygen-dependent step as `FAOXC101C102x`, `dece4coa_x + o2_x → dec24dicoa_x + h2o2_x`. Keep that reaction. |
| Replace one substrate | `HACD224` | Change `CE5157_r` to `CE4831_r`. The corrected ER dehydration is `CE4831_r ⇌ CE4835_r + h2o_r`. This retains the current ID, GPR and bounds and changes the substrate from hydroxy-C24:1 to hydroxy-C22:4 n−6. |
| Replace one substrate | `ACACT224n6p` | Change `CE5156_x` to `CE4833_x`. The corrected peroxisomal thiolysis is `CE4833_x + coa_x → accoa_x + arachdcoa_x`. Cleaving keto-C22:4 n−6 yields acetyl-CoA and arachidonoyl-CoA (C20:4 n−6). |

For an implementation that can only remove and add columns, remove the three old equations and put back the two corrected lipid equations under their original IDs. Both substitutions balance all annotated elements and charge. The ER dehydration then has the same stoichiometry and bounds as existing `RE3153R`, with different gene rules. Retaining these IDs is convenient during review. Consolidating the duplicate later would require reviewing the HACD gene assignments, particularly for enzyme-constrained models. Mammalian HACD enzymes have been assayed in fatty-acid elongation, and purified mammalian peroxisomal oxidase has been assayed on the same C10 substrate/product pair. [HACD enzyme study](https://pmc.ncbi.nlm.nih.gov/articles/PMC5602410/) · [Peroxisomal oxidation assay](https://pmc.ncbi.nlm.nih.gov/articles/PMC1133424/)

## Minimum proof and validation

We solved four separate LPs for each of the 256 subsets of the eight suspect records. The objectives were ATP turnover with glucose as the only electron source and CO₂ as the only carbon outlet, and maximum synthesis of alpha-linolenate (ALA), EPA and DHA with glucose as the sole organic input. All membranes and compartments within the model were retained. At a threshold of 10⁻⁷, there are exactly two smallest **deletion-only** sets of three. Both contain `HACD224` and `ACACT224n6p`. The third is either `HMR_3321` or `RE1519X`. Choosing the former removes the explicitly charge-imbalanced equation. Any solution still feasible when an edited reaction has flux fixed to zero remains feasible when its column is replaced and zero is allowed. Thus the two-record lower bound also applies to ordinary stoichiometric replacements confined to these eight records. The three-record edit in the table was tested directly. [All 1,024 joint LP results](subsets/eight_subsets.tsv) · [Independent lipid-only subset test](subsets/lipid_subsets.tsv)

| Maximum flux | Released model | Three-record proposal |
|---|---:|---:|
| ATP turnover with glucose, no oxygen or other electron acceptor, and no reduced-carbon outlet | 40 | 0 |
| ALA from glucose | 1.925 | 0 |
| EPA from glucose | 1.763 | 0 |
| DHA from glucose | 1.597 | 0 |
| ATP turnover with aerobic glucose | 341.508 | 341.508 |
| EPA or DHA with glucose and 1 unit of supplied ALA, separate demands | 2.647 / 2.399 | 1 / 1 |
| ALA, EPA or DHA with glucose and 1 unit of supplied **omega-6** linoleate, separate demands | 2.899 / 2.624 / 2.377 | **1 / 1 / 1** |

The glucose uptake cap is 10 mmol gDW⁻¹ h⁻¹. Added precursor uptake is capped at 1 in the specified assays. Each product has an independent maximum. The last row exposes an additional misassignment of omega families. Mammalian cell experiments support treating sustained omega-6-to-omega-3 conversion as a separate negative control. [Combined candidate results](paired_tasks.tsv) · [Mammalian essential fatty acid experiment](https://www.journalofdairyscience.org/article/S0022-0302%2805%2972780-6/fulltext)

The three-record proposal preserved feasibility status in all 48 measured culture intervals under both native biomass objectives. Each objective remained feasible in 18 intervals. Across the 36 feasible objective/interval combinations the largest change in maximum growth was 1.8 × 10⁻¹² h⁻¹. The wider eight-record proposal likewise preserved the growth optima within numerical tolerance. Equality of the growth objective leaves room for differences in individual intracellular fluxes. [Paired experimental growth tests](paired_growth.tsv)

## What a more complete curation would change

The three-record proposal leaves four of the six atom-imbalanced lipid equations intact. All four have a direct replacement using a compound already in the same compartment. These changes, together with the two lipid edits above, resolve the six explicit chain-length errors as encoded.

| Reaction | Stored intermediate | C22:4 n−6 replacement |
|---|---|---|
| `FAE224` | `CE5156_r` | `CE4833_r` |
| `3HAD224n6m` | `CE5157_m` | `CE4831_m` |
| `3HAD224n6p` | `CE5157_x` | `CE4831_x` |
| `ACACT224n6m` | `CE5156_m` | `CE4833_m` |

The corrected `FAE224` duplicates the stoichiometry of `RE3151R`. The model also has complete net adrenoyl-CoA-to-arachidonoyl-CoA conversions in `FAOXC2242046m` and `FAOXC2242046x`. Keeping the stepwise lipid reactions with the right intermediates preserves their gene associations and distinguishes the steps. For redox bookkeeping, removing both `HMR_3321` and `RE1519X` leaves the correctly oxygen-coupled `FAOXC101C102x`. Removing only the former resolves the reported electron sink, but still permits the C10 oxidase step to use free FAD in an isolated substrate assay supplied with exchangeable flavin. **The wider candidate therefore removes two redox reactions, edits six lipid equations and adds zero reactions.** [Oxidase direction and cofactor controls](redox/README.md) · [Lipid substrate and feed tests](lipid/precursor_tests.tsv)

Even that wider candidate still makes omega-3 from supplied omega-6. For example, `r1169` esterifies a gamma-linolenoyl-CoA (omega-6) into a cholesterol ester annotated as alpha-linolenate (omega-3). Another reaction, `FAOXC2252053x`, takes a C22:5 omega-6 acyl-CoA and produces C20:5 omega-3 acyl-CoA. These chemically distinct route errors can be investigated even though the original glucose-only tests pass. The appropriate review criterion depends on whether the model will be used with external lipids or for enzyme-specific fluxes. [Linoleate-fed flux witness](subsets/linoleate_witness.tsv) · [Experimental retroconversion of adrenic acid and DHA within their respective families](https://doi.org/10.1016/0005-2760(86)90165-7)

On the original release another two-substrate intervention (`r1169` and `FAOXC2252053x`) removed the omega-3 phenotype even on a linoleate feed. All six atom-imbalanced equations survived that intervention, and arachidonate and adrenate still appeared from glucose alone. A larger diagnostic tested both omega-family directions and identified additional DHA and C24 intermediate errors. This explains why passing a glucose-only demand test is insufficient grounds for declaring the lipid reconstruction corrected. [Substrate substitutions and broader controls](lipid/README.md) · [Comparison with the precursor reconstructions](redox/lipid_lineage.md)

## Reproduce

The [paired-candidate script](compare_candidates.py) uses NumPy and SciPy HiGHS and calls the existing empirical-medium and phenotype audit code. From this directory run `python -B compare_candidates.py`. It compares the release, the minimum deletion candidate, the minimum edit candidate, the two-removal/six-edit alternative and complete removal of the eight flagged reactions. The two native biomass objectives use the same stoichiometric matrix and bounds. Outputs include [paired growth for all 48 WT and ZeLa batch intervals](paired_growth.tsv) and [synthetic-medium tests](paired_tasks.tsv). [Exhaustive enumeration using Gurobi](subsets/eight_subsets.py) · [Individual redox controls](redox/test_redox.py)
