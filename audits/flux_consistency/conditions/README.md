# WT and ZeLa exchange-constrained fluxes

Only 18 of 48 experimental conditions support a steady-state solution with the notebook's exchange and ATP maintenance bounds on either released model. When lactate secretion is withheld, maximizing biomass and minimizing total flux predicts zero lactate secretion in every feasible WT and ZeLa case. The experimental WT batches secrete substantial lactate. The phenotype therefore cannot be inferred from the optimization alone in this setup.

## Growth and lactate

| Test | WT feasible | ZeLa feasible | Interpretation |
|---|---:|---:|---|
| 33 measured exchange lower bounds | 6/18 | 12/30 | Same counts with native generic, native producer and CHO-S biomass objectives |
| Lactate secretion held out | 8/18 | 12/30 | Zero secretion in all 20 feasible conditions with both native objectives |
| Each measured exchange bracketed by ±10% | 8/18 | 13/30 | Sensitivity to measurement error and two-sided bounds |
| Five-gene KO, lactate secretion held out | — | 12/30 | Zero secretion in all 12, as in the unmodified releases |
| `LDH_L` reaction KO, lactate secretion held out | — | 12/30 | Zero secretion in all 12 |
| `LDH_L` and L-lactate exchange both fixed at zero | — | 12/30 | This version imposes the lactate phenotype |

The lower-bound scenario reproduced the input lactate rate in all 18 feasible conditions. With the WT lactate bound removed, the eight feasible WT cultures had a mean measured secretion rate of 0.490 mmol gDW⁻¹ h⁻¹. In WT U1, U2 and U3 over days 2–4 the measured rates were +0.855, +0.926 and +0.807, respectively. Even among alternative flux distributions maximizing biomass in the U1 holdout, lactate secretion only spans 0–0.379. In the comparable ZeLa U5 holdout, the feasible range at maximum biomass is effectively zero. The independent analyzer channel, from the same cultures, reports zero for all 30 ZeLa observations. The supplied exchange channel reports 20 small positive values, up to 0.00775, and ten zeros. A secretion holdout closes uptake, so it cannot assess consumption of extracellular lactate. The two WT rows with negative measured lactate exchange remain tabulated.

In the 18 feasible measured-bound runs, the native generic biomass objective has mean absolute growth errors of 0.0106 h⁻¹ for WT and 0.0107 h⁻¹ for ZeLa. For the CHO-S biomass used in the publication, these errors are 0.0078 and 0.0115 h⁻¹. For example, over days 2–4, WT U1 had measured net growth of 0.03278 h⁻¹. The generic, producer and CHO-S objectives give 0.01807, 0.01887 and 0.02510 h⁻¹, respectively. ZeLa U5 had measured growth of 0.03634 h⁻¹ and the generic objective gives 0.00204 h⁻¹. None of the WT or ZeLa intervals from day 6 onward is feasible under the primary bounds. Thirteen of the 48 measured net rates are negative. Biomass synthesis cannot represent population decline; these observations appear with their original signs.

## Diagnosing discrepancies

- **Maintenance.** Reducing the ATP maintenance floor from 8.5 to zero gives the native generic model 0.04609 h⁻¹ for WT U1 and 0.03923 h⁻¹ for ZeLa U5 over days 2–4. This sensitivity changes only the ATP constraint. Nine of 30 infeasible conditions recover positive modeled growth with this relaxation. The remaining 21 still fail. Zero maintenance is a diagnostic perturbation.
- **Aromatic amino acids.** WT U1 over days 0–2 requires positive net phenylalanine and tyrosine secretion (+0.00893 and +0.01471, respectively), while unmeasured nutrient uptake is closed. Removing maintenance alone, or additionally relaxing either secretion requirement alone to zero, leaves the problem infeasible. Allowing both to reach zero together and removing maintenance restores feasibility with zero biomass. Allowing uptake up to 0.01 of each with maintenance zero gives 0.01531 h⁻¹. This demonstrates a joint conflict under the specified medium. Other relaxations are possible.
- **Intracellular fluxes.** At the same maximum biomass in WT U1 days 2–4, mitochondrial PDH can carry 0–0.474 while its pFBA value is 0.468. `ASP1DC` can also carry 0–0.474 and its pFBA value is zero. Cytosolic and mitochondrial L-LDH and peroxisomal `r0173` can each reach either ±1000 numerical bound in ordinary FVA. Net growth and measured exchange values do not identify those intracellular fluxes. Ordinary FVA here allows cycles and fixes only the primary biomass optimum.
- **ZeLa genotype.** The five-gene scenario removes hamster `Ldha` (100689064) and `Pdk1–4` (100774056, 100758762, 100770270, 100763413). The released Boolean rules disable only `LDH_Lm` and `HMR_9517`. Cytosolic `LDH_L` remains available through the A-like paralog 100770821, and `r0173` retains alternative genes. Separately, the supplied MATLAB ecFBA code explicitly blocks `LDH_L` and `EX_lac_L_e` in ZeLa. The separate reaction and exchange scenarios isolate those decisions on the generic pFBA background. No genotype scenario includes regulatory adaptation or clone-specific expression.

The WT growth/lactate phenotype and the distinct response of experimentally engineered CHO cells are relevant comparisons when assessing the simulations. Independent CHO isotope-tracing studies found high glycolytic lactate flux during exponential growth. An isotopologue abundance or fractional enrichment alone does not identify a net flux, cellular compartment or pathway direction. The repository's local tracer CSVs report peak areas or labeling fractions and were not treated as intracellular rates. A quantitative tracer comparison would require a matched experimental condition and either published fitted fluxes or isotope-aware flux estimation. [Ahn and Antoniewicz, 2011](https://pubmed.ncbi.nlm.nih.gov/21821143/) · [Experimental Warburg-null CHO study](https://www.nature.com/articles/s42255-024-01193-7)

## Inputs and optimization

Inputs are the two JSON files under `iCHO3K/Model/` and the non-checkpoint `uptake_secretion_rates_wt.csv` and `uptake_secretion_rates_zela.csv` files under `Data/Uptake_Secretion_Rates/`. Each of the 34 named exchange columns matches the corresponding value in the supplied raw pickle dictionary. The 48 observed batch/interval pairs span days 0–2, 2–4, 4–6, 6–8, 8–12 and 12–14. The culture-specific rates are normalized to mmol per gram dry cell weight per hour using 200 pg dry weight per cell. Negative exchange flux denotes uptake. Growth is compared with the dataset's stored hourly net growth values.

The numerical setup follows section 5 of `Python/Computational Tests.ipynb` for the exchange bounds and maintenance, applied directly to the corrected generic releases. The original notebook and paper also use context-specific networks. The two native objectives are `biomass_cho` and `biomass_cho_prod`; the `cho_s` run separately uses `biomass_cho_s` on the generic scaffold. Water, protons, oxygen, bicarbonate, sulfate and phosphate exchange bounds are [−1000, 1000]. Four repository sink reactions accept limited uptake at −0.001. Other exchange/sink/demand uptakes start closed. Of 34 measured exchanges, 33 get their measured lower bound and an upper bound of 1000. As in the notebook, ethanol secretion remains allowed and ethanol uptake is closed. ATP maintenance is at least 8.5. Measured growth is withheld. The audit retains infeasible conditions with empty fluxes; the notebook can fall back to different conditions.

The lactate holdouts reset the L-lactate exchange to [0, 1000] and keep all other constraints. The ±10% analysis sets the 33 exchange bounds to measured value ± 0.10 × |value|, fixing recorded zeros tightly. This sensitivity retains the same pFBA scaffold and maintenance. The published ecFBA additionally draws on enzyme capacity and contextualized models. [iCHO3K Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13142139/)

## Reproduction and files

From this directory, the following commands regenerate the outputs. The recorded runs used NumPy 2.4.6 and SciPy 1.17.1 with HiGHS. The primary solve maximizes biomass. The second minimizes the sum of absolute fluxes at that optimum. Each saved vector was checked against the mass balances, bounds and primary optimum; the largest discrepancy across all 208 vectors was below 10⁻⁷. Only magnitudes above 10⁻⁷ count toward the active-reaction totals. Flux tables preserve full numerical precision, including tiny solver residuals.

```sh
python -B audit_conditions.py generic
python -B audit_conditions.py producer
python -B audit_conditions.py cho_s
python -B audit_conditions.py generic_genes
python -B audit_conditions.py producer_genes
python -B summarize_conditions.py
python -B omitted_reactions.py
```

| File pattern | Contents |
|---|---|
| `*_fluxes.tsv` | One row per released reaction (8,369), one column per feasible experimental scenario. Across all five files these contain 208 flux vectors. |
| `*_conditions.tsv` | All 516 condition/scenario combinations, including infeasibility, measured and predicted growth, signed errors (prediction minus observation), exchange and central reaction fluxes, and a link key for the wide table. |
| `summary.tsv`, `interval_summary.tsv` | Counts for all conditions plus means and errors among feasible cases only. |
| `*_diagnostics.tsv` | Paired re-solves for the primary lower-bound model. Status 0 denotes optimality and 2 infeasibility. For feasible cases, the limiting-rate test relaxes one measured lower bound with the largest LP marginal sensitivity. For infeasible cases, the minimum-relaxation LP minimizes the sum of absolute decreases in measured lower bounds. Its solution can be nonunique. |
| `generic_selected_fva.tsv` | Reaction ranges at optimal biomass for representative WT U1 and ZeLa U5 day 2–4 models. |
| `wt_u1_p0_p2_aromatics.tsv` | WT U1 phenylalanine, tyrosine and maintenance perturbations for day 0–2. |
| `wt_u1_p2_p4_pyruvate_controls.tsv` | WT U1 day 2–4 pyruvate-pathway perturbations. The final columns give each active reaction's contribution to formation of the indicated mitochondrial or cytosolic metabolite in one pFBA solution. |
| `omitted_reaction_addbacks.tsv` | Six individual workbook add-backs. The script reads the reaction and attribute rows with openpyxl, creates mass-balance rows for missing metabolites and works on fresh in-memory copies of the generic release. Each sealed cycle witness gives a minimum-total-flux solution with the added reaction fixed to +1 and every boundary fixed to zero. |

In WT U1 days 2–4, the generic growth optimum remains 0.01807 h⁻¹ after closing `PCm`, restricting `OAADC` to oxaloacetate decarboxylation, or applying both. Mitochondrial malate dehydrogenase and aspartate transaminase supply oxaloacetate in these solutions. Closing `PDHm` alone also preserves maximal growth, while `ASP1DC` supplies 0.46847 of β-alanine that reaches mitochondrial malonate semialdehyde through `BALAtmr` and `APAT2rm`. Closing both `PDHm` and `ASP1DC` lowers maximum growth by 11.7% to 0.01596 h⁻¹. In that solution, propionyl-CoA, principally from `MMCDm`, supplies a 3-hydroxypropionate route through `r0365` and `MMSAD3m` that generates 0.44787 of mitochondrial acetyl-CoA. These are network alternatives under one medium and objective. Gene-knockout survival, reaction direction and route activity require independent evidence.

## Six other mitochondrial reactions on the removal list

Each add-back individually preserved the baseline WT U1 day 2–4 growth maximum of 0.01807 h⁻¹ and zero sealed ATP production. The reactions had different consequences for the network.

- Adding `ACONTm` creates a closed three-reaction cycle with the two existing aconitase half-reactions. Running `ACONTam` forward and `ACONTbm` backward already converts mitochondrial citrate to isocitrate through cis-aconitate.
- Adding NAD-dependent `ICDHxm` creates a four-reaction cycle with NADP-dependent `ICDHyrm` and the alternate-cofactor saccharopine reactions `r0525` and `SACCD4m`. `SACCD4m` has NAD in its name and NADP in its reaction equation. `ACONTm` and `ICDHxm` both reached the +1000 bound while the model was sealed.
- Of the three branched-chain ketoacid dehydrogenase reactions, only `OIVD2m` carried flux upon individual restoration, up to 0.01784 at maximal growth. Products of `OIVD1m`, `OIVD3m` and `2OXOADOXm` are absent from the released model (`ivcoa_m`, `2mbcoa_m` and `glutcoa_m`, respectively). Each added product has no consumer, forcing the corresponding flux to zero at steady state.
