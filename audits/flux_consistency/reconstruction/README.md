# From the source workbook to the distributed models

The full workbook allows both ATP hydrolysis and net production of cytosolic D-glucose when all 983 original boundary reactions are sealed. Each objective independently reaches its imposed cap of 1,000. Both remain at that cap after the notebook's glucose and TCA exclusion lists. Applying the ATP exclusion list as well reduces both maxima to numerical zero. Removing the subsequently identified blocked reactions preserves that outcome. The tests determine what the combined lists accomplish. They do not establish which individual exclusions are necessary. [Pruning-stage LP results](pruning_probes.tsv)

## Source-to-release inventory

The workbook contains 10,021 rows in `Rxns` and 983 in `BoundaryRxns`. All 7,377 source metabolites occur in its 11,004 equations. For each retained reaction, the adapter checks every stoichiometric coefficient against the released generic JSON. It also checks internal bounds and retained metabolite formulae, names, charges and compartments. The independent [release comparison](../structure/findings.md) verifies that the production variant has the same feasible region. [Workbook](../../../iCHO3K/Dataset/iCHO3K.xlsx) · [Executable builder](../../../Python/Model_builder.ipynb)

| Fate in the executable builder | Internal rows | Boundary rows | All rows |
|---|---:|---:|---:|
| Retained in the release | 7,601 | 768 | 8,369 |
| Explicit glucose exclusion list | 9 | 0 | 9 |
| Explicit TCA exclusion list | 3 | 0 | 3 |
| Explicit ATP exclusion list | 115 | 0 | 115 |
| Removed as blocked after the explicit exclusions | 2,293 | 215 | 2,508 |

For the blocked-reaction test, the builder opens exchanges and sinks bidirectionally and demands outward. Fixing the 127 explicitly listed reactions to zero leaves 10,877 candidates. A Gurobi LP on the full source matrix certified that the summed feasible flux of 1,105 putatively blocked one-way reactions is zero. Individual minima and maxima verified the remaining 1,403 bidirectional candidates were blocked at a tolerance of 10⁻⁷. The 8,369 retained columns have feasible signed flux in the released model under the same open-boundary rules. Those fluxes also satisfy the larger matrix when the deleted columns have zero flux. Each source row has its worksheet row number, exclusion list, flux evidence, bounds, equation and chemical balance. [All 11,004 source rows](source_reactions.tsv) · [Retained flux directions](../cycles/reaction_directions.tsv)

## What pruning changes

| Cumulative pruning stage | Reactions | Sealed ATP maintenance | Sealed glucose demand |
|---|---:|---:|---:|
| Full workbook | 11,004 | 1,000 | 1,000 |
| After glucose list | 10,995 | 1,000 | 1,000 |
| After glucose and TCA lists | 10,992 | 1,000 | 1,000 |
| After all explicit lists | 10,877 | 0 | 0 |
| Released reaction set | 8,369 | 0 | 0 |

The same pattern holds when inorganic uptake is allowed with oxygen and bicarbonate, with oxygen excluded, and with bicarbonate excluded. Each run maximizes either the existing ATP maintenance reaction or an added irreversible drain for `glc_D_c`. The added glucose drain is closed during ATP optimization. All source boundaries are closed in both directions for sealed tests. The other media permit secretion through boundaries, with uptake restricted to water, protons, oxygen, bicarbonate, sulfate and phosphate, subject to the named omissions. This overrides the workbook's original boundary settings, which include 19 forced uptakes. Absolute steady-state residuals remain below 8 × 10⁻¹² across all 40 solves. The largest absolute near-zero objective is below 2 × 10⁻¹¹. The 1,000 cap is in model flux units. [All optima and residuals](pruning_probes.tsv)

## Chemistry of excluded reactions

Of 2,635 omitted columns, 2,072 are internal reactions with explicit formulae. Of these, 1,967 balance as written, 22 have nonhydrogen elemental discrepancies, and 83 have only hydrogen or charge discrepancies. Among the 22 heavy-element flags, five are explicitly excluded and 17 are removed as blocked. For example, the excluded `GAUGE-R06128` has a net gain of 69 carbon atoms and `GAUGE-R06238` loses 75. Both use glycan/lipid-carrier species whose chain definitions need reconciliation. The blocked `HMR_5285` produces a large pool of free amino acids from lysosomal `glyc_l`, ATP and water, gaining 1,390 carbon atoms and 409 nitrogens per encoded turnover. The remaining omitted rows comprise 343 with unspecified groups, five with representative structures and 215 boundary reactions. Every row records signed residuals and missing charge or formula information. The [release chemistry report](../structure/findings.md) gives the corresponding interpretation for reactions used in simulations. [Source reaction results](source_reactions.tsv)

## Reproduction

Run from the repository root with Python, openpyxl, NumPy, SciPy/HiGHS and a licensed Gurobi installation. The two scripts read the workbook without writing to it and create TSVs in this directory. The source index cross-checks the [released structural table](../structure/reaction_chemistry.tsv) and the [released direction table](../cycles/reaction_directions.tsv).

```sh
python -B audits/flux_consistency/reconstruction/source_index.py
python -B audits/flux_consistency/reconstruction/probes.py
```

The shared [workbook adapter](workbook.py) matches the notebook's `Rxns` to `Attributes` row order, checks reaction IDs, parses the source equations and constructs a sparse stoichiometric matrix. It reads the three exclusion lists from executable notebook assignments. The [index calculation](source_index.py) uses the same formula parser and proxy convention as the release audit. The [stage tests](probes.py) retain internal workbook bounds and adjust only the boundary conditions, objective and stage-specific reaction availability.
