# Reaction chemistry and mass conservation

The two released JSONs at commit `65b6e10` encode the same 8,369 reaction columns, GPRs, bounds and metabolite annotations. Of 6,398 internal reactions with explicit elemental formulae, 112 fail element or charge balance. Six of the failures connect C22 polyunsaturated acyl-CoAs to C24 monounsaturated intermediates. Disabling these six reactions together eliminates three spurious glucose-to-omega-3 predictions in the accompanying phenotype tests. [Per-reaction results](reaction_chemistry.tsv) · [Phenotype controls](../phenotypes/tasks.tsv)

The dipeptide and folate findings below describe that historical revision. The [pathway curation and controls](../curated_release/pathway_curation.md) give the corrected equations and results for the current parents.

## Coverage

| Category | Reactions | Balanced as encoded | Interpretation |
|---|---:|---:|---|
| Internal, explicit molecular formulae | 6,398 | 6,286 | 20 have a nonhydrogen elemental residual. Another 92 have only hydrogen or charge residuals. |
| Internal, unspecified chemical groups | 1,180 | 991 | 135 have explicit heavy-element residuals, 30 have a group residual without an explicit heavy-element residual and 24 have only H or charge residuals. Group cancellation does not establish identity of the attached structures. |
| Internal, representative structures | 9 | 6 | Two cytochrome-carrier reactions have charge residuals. One glycogen reaction has an elemental residual. |
| Biomass objectives and assembly | 14 | 0 | These empirical equations assemble model-defined macromolecular pools. ATP maintenance is tested as ordinary chemistry. |
| Single-metabolite exchanges, demands and sinks | 768 | 0 | These explicitly add or remove material. |

The 92 concrete H/charge discrepancies comprise 35 H-only, 47 charge-only, five with equal signed H and charge discrepancies, and five with unequal nonzero H and charge discrepancies. A compensating proton balances both quantities only in the equal-signed case. All released formula strings parse. `dnac_n` is missing a charge, affecting `DMT` and `SK_dnac_n`. Five base IDs have different elemental vectors or charges across compartments after repeated symbols are combined: `3hohexscoa`, `CE0074`, `CE1447`, `cdprbtl` and `lnlncacoa`. These differences merit checking protonation states, chain identities and transport stoichiometry together. [Per-reaction results](reaction_chemistry.tsv)

| Reactions with a concrete residual and any feasible flux | Boundaries sealed | Released bounds | Builder-open bounds |
|---|---:|---:|---:|
| Nonhydrogen elemental residual | 0 of 20 | 14 of 20 | 20 of 20 |
| Hydrogen or charge only | 12 of 92 | 80 of 92 | 92 of 92 |

The flux-direction tests permit any feasible steady-state solution under the named bounds. They measure capacity, and they allow internal circulation. Under sealed bounds, eight H-only and four charge-only discrepancies can participate in such circulations. [Direction-test implementation](../cycles/directions.py)

## Findings that affect pathway interpretation

1. **Six fatty-acid reactions change chain length and unsaturation at the wrong step.** `3HAD224n6m/p` hydrate C22:5-CoA into a named hydroxy-C24:1-CoA, creating C₂H₁₀. `ACACT224n6m/p` cleave the paired oxo-C24:1-CoA into acetyl-CoA and C20:4-CoA, losing C₂H₁₀. ER `FAE224` creates and `HACD224` loses the same atoms. Review both the referenced `CE5156`/`CE5157` identities and other reactions using these genuine C24:1 intermediates before replacing model entries. In the glucose test, disabling only `HACD224` reduces maximal α-linolenate from 1.925 to 1.887. Disabling all six reduces α-linolenate, EPA and DHA production to zero from 1.925, 1.763 and 1.597, respectively. The hydration step alone should conserve carbon number. [Hydratase chemistry](https://enzyme.expasy.org/EC/4.2.1.17) · [Phenotype controls](../phenotypes/tasks.tsv)
2. **Peroxide reduction discards one oxygen in `ASCBOX`.** The stored equation consumes one ascorbate and one peroxide and releases dehydroascorbate and one water. With the release's molecular species, adding one proton to the left and a second water to the right balances the overall equation. The entry is gene-free, score 1. Whether CHO performs this conversion at the simulated rate requires separate evidence. The glucose pFBA solutions use this column for glutamine, glutamate, glycine and serine production. [IUBMB overall chemistry](https://iubmb.qmul.ac.uk/enzyme/EC1/11/1/11.html) · [pFBA fluxes](../phenotypes/pfba_witnesses.tsv)
3. **A folate substitution creates a nitrogen in `HMR_9726`.** Formyl-THF plus glutamate gives formiminoglutamate plus THF, consuming one proton. The stored reaction gains N and loses O. The same gene, `100754097`, already supports `GluForTx`, which uses formimino-THF and conserves mass and charge. Together, these two columns and `FTCD` can algebraically convert formyl-THF plus four protons to methenyl-THF plus ammonium. The suspect column can carry flux under builder-open bounds and is blocked at released bounds. [Curated human FTCD reaction](https://reactome.org/content/detail/R-HSA-70920)
4. **An atom-balanced reaction assigns an experimentally contradicted ATP cost to carnosine.** Both `CARNS1` and `r0283` use gene `100765077`, β-alanine and histidine. The former releases ADP and phosphate, the latter AMP and pyrophosphate. Purified carnosine synthase produced stoichiometric ADP. The AMP-forming entry has the higher model confidence score, 4 versus 3. The analogous `r0465` homocarnosine equation also deserves review. The same automated screen found a second pair, `ACCOAL` and `ACS2`, assigning different ATP products to propionyl-CoA synthesis and sharing the `Acss2` gene. Both propionate entries carry score 4. [Carnosine synthase experiment](https://pmc.ncbi.nlm.nih.gov/articles/PMC2843183/) · [Acyl-CoA synthetase experiments](https://pmc.ncbi.nlm.nih.gov/articles/PMC8026699/)
5. **Other substrate identities disagree with the chemistry.** `DOPAOQCYS` reacts the C9 L-DOPA quinone with cysteine to make a C11 dopamine conjugate, losing C and two O. The release contains the C8 dopamine quinone `CE5276_c`, whose use would balance the stated cysteine addition. In `HPDECEm`, C17:1-CoA hydrolysis yields a free acid annotated C15H27O2 despite its C17 name. The authoritative formula for the neutral C17:1 acid implies C17H31O2⁻. `HMR_9561` uses retinyl palmitate annotated C36H58O3, whereas the reference ester is C36H60O2. Review proton release alongside the ester formula. [Dopamine and DOPA quinone products](https://medicaljournalssweden.se/actadv/article/download/16998/20850) · [Heptadecenoic acid](https://pubchem.ncbi.nlm.nih.gov/compound/2-Heptadecenoic-acid) · [Retinyl palmitate](https://webbook.nist.gov/cgi/cbook.cgi?ID=79-81-2)
6. **One pseudo-metabolite can amplify a carbon-output readout.** `HMR_9727` delivers one C24 glycogen proxy and UDP for one UDP-glucose, yielding a nominal excess of 18 carbon atoms per turnover. `HMR_9728` and `EX_M03161_e` allow export of the proxy. The enzyme adds one glucosyl residue to an existing chain. Polymer initiation, length units and boundary-output units must be reconciled together. [IUBMB glycogen synthase reaction](https://iubmb.qmul.ac.uk/enzyme/EC2/4/1/11.html)

The remaining concrete heavy-element flags include four score-4 n-3 acyl-CoA reactions (`ACOAD225n3m/p` and `DDCI225n3m/p`) whose neutral O18 thioester annotations differ from the O17, −4 counterparts. The involved `DECR226n3m/p` reactions also lose four H as written. In bile-acid metabolism, `HMR_1741` gains O and `HMR_1743` loses O around their shared `M01081_c` intermediate, while `HMR_1754` gains three O. `HMR_6703` loses O and `HMR_6813` gains two O while coupling cytosolic chemistry to ER water/protons. Each is enumerated with full stoichiometry in the table. Both `PDHm` and `ASP1DC` pass the elemental and charge screen. That check does not address their gene evidence or physiological flux.

## Strictly positive conserved molecular masses

For each scope we solved for nonnegative molecular masses satisfying every internal reaction's mass equation. A second variable for each metabolite, bounded between 0 and 1 and capped by that metabolite's mass, measures whether its mass can be positive at all. The mass equations are homogeneous, so scaling and summing feasible solutions allows all individually possible metabolites to reach 1 together. A zero in the optimal indicator therefore identifies a forced zero mass. The count describes the extent of the contradiction across the network. It cannot locate an independent error at every affected metabolite. [Original stoichiometric-consistency method](https://pubmed.ncbi.nlm.nih.gov/18697772/) · [Metabolite results](metabolite_mass_consistency.tsv)

| Scope | Reactions | Participating metabolites | Forced zero |
|---|---:|---:|---:|
| All internal, excluding biomass | 7,587 | 4,685 | 1,628 |
| Concrete internal | 6,398 | 3,870 | 1,345 |
| Atom- and charge-balanced concrete control | 6,286 | 3,846 | 0 |

An exact signed sum provides a short certificate. `−MELATNOX + NOS2 − NWHARGOR + RE2426C` leaves four cytosolic protons and cancels every other term. If all four columns conserved positive masses, the mass of four protons would equal zero. This is a chemical-identity check with freely signed coefficients. The released lower bound of zero for `MELATNOX` prevents this sum from acting as a proton source in that direction.

## Disconnected components and duplicate equations

The reaction–metabolite incidence graph has a main component with 8,356 reactions and 4,684 metabolites. Its four detached components comprise three adenosylcobalamin pools connected by four transports, three C8:1-acylcarnitine pools connected by three transports, three carboxy-α-tocotrienol pools connected by three transports, and two β-tocopherol pools connected by one transport, one exchange and one demand. The first three components admit only redistributions around cycles at steady state. The β-tocopherol component needs uptake, which is closed at the released bounds. Every released metabolite occurs in at least two reaction columns.

There are 27 pairs of proportional stoichiometric columns with exactly the same compartment-specific metabolites, after signed scaling. All 54 members can carry flux with closed boundaries. In 26 pairs the two entries permit different directions relative to the same oriented equation. For example, `ALAt4` is inward-only while `ALAt4rev` is reversible, and `r0330` and `r0331` permit opposite one-way directions. These cases warrant direction, coupling and GPR review before merging reactions. Distinct transporters can legitimately catalyze the same conversion.

## Reproduction and columns

From the repository root, run the following with the combined [reaction-direction table](../cycles/reaction_directions.tsv) present. The structural screen uses Python's standard library. The mass-consistency calculation uses NumPy and SciPy with HiGHS.

```sh
python3 audits/flux_consistency/structure/audit_chemistry.py --with-directions
python3 audits/flux_consistency/structure/mass_consistency.py
```

Omitting `--with-directions` regenerates the chemistry columns without the LP-direction join. The per-reaction TSV stores the equation in forward orientation even when its bounds permit reverse flux. Residuals are products minus reactants using the stored compartment-specific formulae and charge, with exact decimal reaction coefficients. The category distinguishes boundary, biomass, R/X/Y groups, representative glycogen/biomass/protein-carrier formulae and explicit molecular formulae. The last category means the annotations are numerically interpretable. Independent verification of each compound identity requires source curation. The sparse signed mass certificate is also checked in code.
