# Section 5 culture pFBA

The assay maximizes `biomass_cho_s` and then minimizes total absolute reaction flux at the optimum. Uptake and secretion measurements identify the line, batch and interval. The two distributed parent models have identical stoichiometry and bounds and use the same CHO-S objective in this assay. Their native generic and producer objectives are evaluated in the separate growth comparison. [Notebook section 5](../../../Python/Computational%20Tests.ipynb#pFBA) · [Native biomass objective comparison](culture_comparison.tsv)

## Results

| Reconstruction | Measured-rate feasible | Additional with looser sinks | Additional on interval medium | Total with ATPM ≥ 8.5 | Additional with ATP floor removed |
|---|---:|---:|---:|---:|---:|
| Previous parent (`fbe8da8`), 48 intervals | 19 | 0 | 16 | 35 | 0 |
| Curated parent, 48 intervals | 19 | 0 | 16 | 35 | 0 |
| Published reduced models, 27 intervals | 20 | 0 | 4 | 24 | 3 |

The curated parent supports 15 of 18 WT intervals and 20 of 30 ZeLa intervals under the ATP-constrained protocol. All 35 feasible pFBA solutions carry 8.5 ATP maintenance. The 16 cases rescued by the interval medium all remain feasible when ethanol uptake is closed. Closing it reduces the growth ceiling in five of those cases, by up to 0.00750 h⁻¹. The same 35 intervals were feasible before curation. The largest growth change relative to `fbe8da8` was 0.000033 h⁻¹. Isolating the stearidonate edit by comparing with the immediately preceding parent (`aecffb4`) gave the same feasibility classification and biomass flux to the ten significant digits reported for all 35 intervals.

In WT U1 days 2–4, CHO-S growth is 0.03511 h⁻¹ after curation, 0.03514 h⁻¹ before and 0.03278 h⁻¹ observed. Mean absolute error across the 19 measured-rate solutions is 0.00903 h⁻¹. For the 16 different intervals recovered by the alternative medium it is 0.02375 h⁻¹. Several late intervals exhibit measured net cell loss, whereas the biomass reaction has a minimum of zero. The notebook plots show infeasible intervals and mark net cell loss. Their error metric is restricted to solutions under measured bounds with nonnegative observed growth: 0.00580 h⁻¹ across six WT intervals and 0.01128 h⁻¹ across twelve ZeLa intervals.

## Media and ATP maintenance

1. **Measured rates.** Use each replicate’s 33 measured non-ethanol exchange rates as lower bounds with upper bounds of 1,000. Open water, protons, oxygen, bicarbonate, sulfate and phosphate to ±1,000. Allow four glycosylation-related sinks to import up to 0.001 each and close all other uptake. Open the biomass reaction to [0, 1,000] and require ATP maintenance of at least 8.5 mmol gDW⁻¹ h⁻¹.
2. **Looser sink uptake.** On infeasibility, expand the uptake limits of the same four sinks to 0.01 and retry with identical exchange measurements and ATP demand.
3. **Interval-specific medium.** On continued infeasibility, restore the condition-specific exchange ranges and keep the wider sink allowance and ATP demand. For the parent, the ranges come from the repository’s WT and ZeLa interval dictionaries and the section 2 WT P0–P2 preparation. Ethanol uses the extraction range [−0.1, 0.1]. For a published reduced model, the ranges come from its own stored boundary bounds. Many of the interval ranges replace a mandatory secretion with a smaller lower bound and impose a finite upper bound. The per-condition table lists the measured exchanges whose bounds changed. The interval inputs are shared among replicates of a line at the same timepoint.
4. **Historical ATP sensitivity.** A separate optional diagnostic allows a zero ATP maintenance floor only for conditions that remain infeasible. These outcomes are reported separately and excluded from the notebook’s ATP-constrained growth plots.

The archive includes 9 WT and 18 ZeLa reduced models. Twenty-four of its 27 models omit at least one measured exchange. As in the original notebook, only measured exchanges present in each reduced model can be constrained. All 33 rates are applied in every curated-parent condition. The deposited inputs map cystine to cysteine exchange and a combined butyrate/2-hydroxybutyrate signal to 2-hydroxybutyrate exchange. These species assignments, covariation of measured rates and uncertainty in maintenance and oxygen availability affect comparison with cultured cells. [Rate preparation](../../../Python/Calculate_specific_rates.ipynb) · [Measured rates](../../../Data/Uptake_Secretion_Rates) · [Section 5 implementation](../../../Python/Utils/section5_pfba.py)

## Reproduction

Run `python -B audits/flux_consistency/curated_release/section5_benchmark.py` from a checkout containing revision `fbe8da8`. The benchmark evaluates the previous parent, the rebuilt parent and the published reduced archive. The notebook and benchmark call the same condition and pFBA functions. The final two columns of the results show a further check on rescued curated-parent conditions, with ethanol uptake closed and every other interval-medium bound retained. Blank fluxes denote infeasible optimizations or an unrequested sensitivity. Oxygen and ATP flux units are mmol gDW⁻¹ h⁻¹ and growth is h⁻¹. [Per-condition results](section5_pfba.tsv)
