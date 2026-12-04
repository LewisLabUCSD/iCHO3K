# Flux assays for the section 2.1 exclusions

The tests read the current reconstruction workbook and the three removal lists from the build notebook. Each test starts before the builder discards blocked reactions. An add-back restores the source bounds on its existing stoichiometric column. This permits other reactions that required its products or substrates to reactivate. The baseline fixes the 127 listed reactions at zero. The generic release and this baseline were checked separately under every objective in the panel. The generic and producer releases have the same stoichiometry and bounds. The representative growth assay uses the generic biomass objective.

## Outputs

- [Individual add-backs](addback_individual.tsv) reports the maximum of each tested objective with just the named reaction restored. The direction columns report the direction(s) that suffice with that reaction restored alone.
- [Grouped add-backs](addback_groups.tsv) includes each historical list, each pair of lists, and all 127 reactions together.
- [Interacting add-backs](addback_interactions.tsv) gives examples that restore an otherwise-zero phenotype although their members individually pass the same test. Removing any member of a reported set abolishes the phenotype with the other 127 exclusions held in place. The sets within each assay are disjoint. Additional, overlapping interactions can exist.
- [Exhaustive pair counts](addback_pair_summary.tsv) and [all positive pairs](addback_pairs.tsv) cover every pair of single-negative reactions in the sealed ATP, sealed glucose, carbon-free glucose-export and masked-peroxide assays. A zero optimum for a superset certifies that every subset is also negative. Positive groups were subdivided until single pairs were tested directly.
- [Biological candidate groups](addback_candidates.tsv) tests the three branched-chain dehydrogenase reactions with and without `2OXOADOXm` and `ICDHxm`. [Fatty-acid specificity](addback_lipid_panel.tsv) tests the complete 112-pair panel with seven omega-3 and eight omega-6 fatty acids, using nonnegative product demands and one supplemented precursor at a time. A zero sum certifies every product in the group is zero.
- [Independent solver checks](addback_independent_checks.tsv) compare fresh SciPy/HiGHS optima with Gurobi on the workbook baseline, full restoration and selected individual and multi-reaction witnesses.
- [Flux witnesses](witnesses_flux.tsv) gives one minimum-total-absolute-flux steady state for each positive singleton and each reported interaction in the eight artifact assays. The target was fixed to 1 mmol/gDW/h or to the maximum when below 1. A witness demonstrates feasibility; individual intermediate fluxes can have equally optimal alternatives.

## Media and readouts

All flux units are mmol/gDW/h except biomass in h⁻¹. Flux variable bounds cap many assay maxima at 1,000. A value at that cap is evidence of feasibility. Its magnitude is determined by the model bounds. A zero denotes magnitude at or below 10⁻⁷. The solver uses 10⁻⁹ primal and dual feasibility tolerances. Each LP solution is checked for bound and steady-state residuals below 10⁻⁷. The three diagnostic demand columns are normally closed. Each is opened only for its own target.

| Column | Allowed boundary flux and interpretation |
|---|---|
| sealed_ATPM | All native boundary reactions closed. ATP maintenance requires a source of free energy. A positive maximum is an energy-generating cycle. |
| sealed_glucose | All native boundaries closed. An irreversible demand removes cytosolic D-glucose. Positive flux creates a carbon-bearing product in a closed system. |
| C_free_glucose_export, C_free_ATPM | Water, protons, oxygen, phosphate and sulfate can enter. Bicarbonate, glucose and other carbon sources cannot enter. All native boundaries can secrete. Glucose is measured with the native extracellular D-glucose exchange. Positive ATP in this assay requires investigating energy/redox bookkeeping in this particular CHO model and medium. |
| anoxic_glucose_ATPM | Allows glucose uptake up to 10, bidirectional H₂O/H⁺ and CO₂ secretion. Oxygen, alternative electron acceptors, lactate and other reduced organic outputs are closed. A positive maximum violates the no-acceptor control. Normal ATP production by lactate fermentation is outside this test. |
| inorganic_peroxide | Water, protons, oxygen, bicarbonate, phosphate and sulfate can enter. Organic substrates and reduced electron donors cannot enter. H₂O₂ is measured through its extracellular exchange. The current release already has two known routes. |
| masked_inorganic_peroxide | Same medium, with ACOAD183n3p and HMR_3316 temporarily fixed at zero. Additional positive results reveal a source of peroxide beyond the two previously identified reactions. The two closures are diagnostic. |
| linoleate_to_EPA, ALA_to_arachidonate | Inorganic medium plus ammonium, glucose uptake up to 10 and the named fatty acid up to 1. Individual cytosolic demands measure production of the opposite family's product. |
| WT_U1_growth | Actual exchange rate lower bounds for WT batch U1, days 2–4, with ATP maintenance at least 8.5. Used as a functional comparison. An increase in maximum growth by itself does not demonstrate an artifact. |

For each named reaction, `sealed_single_min/max` are its directional feasible extrema in a completely closed network when it alone is restored. Positive or negative flux exposes an internal circulation, which can include equivalent isoenzymes, transport copies or opposite reaction encodings. The separate ATP and glucose readouts determine whether this circulation can produce a net output. `open_single_min/max` use the builder's open exchanges and sinks with irreversible demands and zero growth requirement. A nonzero range shows structural connectivity. `WT_single_min/max` are directional ranges constrained to within 10⁻⁸ h⁻¹ of maximal biomass in the representative WT condition. The `sealed_all` and `open_all` ranges restore all 127 reactions together.

For each artifact absent from the baseline, the algorithm first removes every individually positive add-back. It tests the remaining reactions as a group. Starting from an LP flux witness, it successively removes reaction IDs while preserving a positive objective, then individually verifies the necessity of every remaining member. It excludes that entire set and repeats until the residual pool is negative in the same assay. This establishes inclusion-minimal examples under the tested bounds. It does not optimize cardinality or enumerate every possible subset.

Run `addback_tests.py` first, then `addback_pairs.py`, `addback_candidates.py`, `addback_lipid_panel.py` and `addback_verify.py`, using the paths under `audits/flux_consistency/excluded_reactions/` from the repository root using Python with gurobipy, a suitable Gurobi license, SciPy, NumPy, and openpyxl.

Inputs were the source workbook (SHA-256 `e9c791fb4226fc8de7a57904c1a73e9b607a91a37a2b084910a05077bc357007`) and the generic JSON (SHA-256 `c4adb7382e90dcf27c3c22c55142890733ecc7429d9452654d5e21260b20a3ed`).
