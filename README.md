# iCHO3K

<p align="left">
  <a href="https://doi.org/10.1016/j.cels.2026.101574">
    <img alt="Cell Systems DOI" src="https://img.shields.io/badge/Cell%20Systems-10.1016%2Fj.cels.2026.101574-5A5A5A">
  </a>
  <img alt="COBRApy" src="https://img.shields.io/badge/COBRApy-compatible-blue">
  <img alt="MATLAB" src="https://img.shields.io/badge/MATLAB-COBRA%20Toolbox-orange">
  <img alt="Model" src="https://img.shields.io/badge/iCHO3K-model%20repository-brightgreen">
  <img alt="Formats" src="https://img.shields.io/badge/formats-SBML%20%7C%20JSON%20%7C%20MATLAB-informational">
</p>

> A community-driven, genome-scale metabolic reconstruction and analysis toolkit for Chinese Hamster Ovary (CHO) cells.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="iCHO3K/banner/Graphical Abtract.png">
    <source media="(prefers-color-scheme: light)" srcset="iCHO3K/banner/Graphical Abtract.png">
    <img src="iCHO3K/banner/Graphical Abtract.png" alt="iCHO3K metabolic network overview" width="1000">
  </picture>
</p>

**Quick links:** [Installation](#installation--setup) · [Create model](#create-icho3k-model) · [Pre-process](#pre-process-icho3k-for-context-specific-model-generation) · [Citing](#citing) · [License](#license)

**Highlights**
- **Published reconstruction:** 11,004 reactions • 7,377 metabolites • 3,597 genes • 3,489 mapped protein structures
- **Use cases:** context-specific modeling (WT vs ZeLa), pFBA/ecFBA, flux sampling, subsystem coverage, structure-guided hypotheses (e.g., putative PEP allosteric inhibition of PFK)  
- **Artifacts:** curated datasets, notebooks (Python & MATLAB), figures, and utilities to reproduce key analyses

**Model provided in this repository**

The [model directory](iCHO3K/Model/) contains the unblocked generic and producer CHO models in JSON, SBML and MATLAB formats. They share the same network (8,407 reactions, 4,725 metabolites and 2,953 genes) and use different biomass objectives. Their boundary settings support context-specific extraction with mCADRE. See [Model formats & I/O](#model-formats--io) to load a model.

To build the full reconstruction from the Excel dataset or regenerate an unblocked model, run the [model builder](Python/Model_builder.ipynb) from the `Python/` directory. The [curation history](audits/README.md) documents changes since the published reconstruction.

If you use this repository or the iCHO3K model, please see **Citing** below.

---

## Table of contents

- [Repository layout](#repository-layout)
- [Installation & setup](#installation--setup)
- [Create iCHO3K Model](#create-icho3k-model)
- [Pre-process iCHO3K for context-specific model generation](#pre-process-icho3k-for-context-specific-model-generation)
- [Reproducing key analyses](#reproducing-key-analyses)
- [Data & provenance](#data--provenance)
- [Model formats & I/O](#model-formats--io)
- [Solvers & performance tips](#solvers--performance-tips)
- [Contributing](#contributing)
- [Citing](#citing)
- [License](#license)
- [Maintainers & contact](#maintainers--contact)
- [Acknowledgments](#acknowledgments)
- [FAQ / Troubleshooting](#faq--troubleshooting)

---

## Repository layout

```
Analyses/
├── conf_score_distribution.png            # Confidence Score distribution across all reactions from iCHO3K
├── data_preprocessing/                    # ZeLa vs WT growth rate and spent media data analysis
├── ecFBA and Flux Sum/                    # ZeLa vs WT ecFBA and Flux Sum datasets
├── growth_rate_pred/                      # pFBA simulations from ZeLa and WT context-specific models
├── recons_comparisons/                    # Plot comparisions between iCHO3K and previous CHO reconstructions
├── Relevant_mets/                         # Analysis of subsystems related to metabolites relevant to biomass sysnthesis
├── sampled_results/
├── subsystem_overview/                    #Subsystem/System classification sunburst plot
└── tSNE/                                  #tSNE embedding analysis

Data/                         
├── Context_specific_models/              # Context-specific ZeLa and WT reduced and ec models (MAT)
│   └── unblocked_ecModel_generic/        # Generic iCHO3K ec model
│
├── GPR_Mapping/                          # Supplementary data for GPR Mapping from Recon3D to iCHO3K
├── Gene_Essentiality/                    # Set of experimentally validated CHO essential genes
├── Metabolites/                          # Supplementary data for metabolites information
├── Orthologs/                            # Ortholog mapping information from Human to Chinese Hamster
├── Reconciliation/                       # Source reconstructions & derived models and datasets
│   ├── datasets/
│   └── models/
│
├── Uptake_Secretion_Rates/               # Pre-processed uptake and secretion rates from ZeLa fed-batch data
└── ZeLa Data/                            # ZeLa 14 fed-batch raw transcriptomics and spent media data

iCHO3K/
├── Dataset/                              # iCHO3K source dataset for model generation
└── Model/                                # iCHO3K generic **unblocked** model variants

Matlab/
├── ecFBA/                               # ecFBA scripts
├── Model_Extraction/                    # Model Extraction with mCADRE scripts
├── Standep/                             # ubiquityScore calculation with Standep
├── main_Model_Extraction.m              # Main code for mCADRE model extraction
└── main_standep.m                       # Main code for Standep data preprocessing

Python/
├── Network Reconstruction/              # Notebooks related to the reconciliation of previous reconstructions and building of iCHO3K
│   ├── Genes.ipynb                      # Retrieval of Gene information from databases
│   ├── Metabolites.ipynb                # Integration of metabolite information, de-duplication and analysis
│   ├── Reactions.ipynb                  # Reconciliation of previous CHO and Recon3D reconstructions, de-duplication, subsytem re-organization 
│   └── retrieveTurnoverNumber.ipynb     # Fetch turnover numbers and molecular weights from the BRENDA
│                 
├── Supplementary Notebooks/             # Supplementary Notebooks with extra information of previous reconstructions
├── Comparison of Metabolic Reconstructions.ipynb    # Comparison of iCHO3K with previous CHO reconstructions
├── Computational Tests.ipynb            # pFBA Simulations & tSNE embeddings
├── Model_builder.ipynb                  # iCHO3K Model Buider
├── Calculate_specific_rates.ipynb       # Preprocess of spent media data into GEM fluxes
└── ZeLa_fluxomics.ipynb                 # ZeLa fluxomics data

```

> **Large files:** Some assets may use **Git LFS**. If you see pointer files, run:
> ```bash
> git lfs install
> git lfs pull --include="Data/**"
> ```
> **Optional:** clone without data, then fetch only Data/:
> ```bash
> GIT_LFS_SKIP_SMUDGE=1 git clone <repo-url>
> cd iCHO3K && git lfs install
> git lfs pull --include="Data/**" --exclude=""
> ```


---

## Installation & setup

### Option 1 — Recommended (via environment.yml)
Create the conda environment from the repository definition:

```bash
conda env create -f environment.yml
conda activate icho3k
```

### Option 2 — Pip-only (subset)
For a pip installation, use the packages listed in `requirements.txt`.
```bash
python -m venv .venv && source .venv/bin/activate  # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

### Optional: graph utilities & network export
```bash
# conda-forge (recommended)
conda install -c conda-forge graphviz pygraphviz ndex2
# If you use pip for pygraphviz, ensure system Graphviz is installed first.
```

> If you plan to use commercial solvers (e.g., Gurobi/CPLEX), install them separately and set the solver in your code (see **Solvers & performance tips**).


### MATLAB (optional)
- MATLAB R2022b+ recommended (earlier versions likely workable).
- Add the repository’s `Matlab/` directory and the required COBRA Toolbox functions to your MATLAB path.

---

## Create iCHO3K Model
```python
import pandas as pd
import cobra
from cobra import Model, Reaction, Metabolite
from cobra.io import save_json_model, save_matlab_model, write_sbml_model
from tqdm.auto import tqdm

# Run from Python/, as in the build notebook.
FILE_PATH = '../iCHO3K/Dataset/iCHO3K.xlsx'
metabolites      = pd.read_excel(FILE_PATH, sheet_name='Metabolites')
rxns             = pd.read_excel(FILE_PATH, sheet_name='Rxns')
rxns_attributes  = pd.read_excel(FILE_PATH, sheet_name='Attributes')
boundary_rxns    = pd.read_excel(FILE_PATH, sheet_name='BoundaryRxns')
genes_df         = pd.read_excel(FILE_PATH, sheet_name='Genes', dtype={'Gene Entrez ID': str})
rxns_attributes = rxns_attributes.set_index('Reaction', verify_integrity=True).loc[rxns['Reaction']].reset_index()

# Create a cobra model and add reactions
model = Model("iCHO3K")
lr = []
for _, row in rxns.iterrows():
    r = Reaction(row['Reaction'])
    lr.append(r)    
model.add_reactions(lr)

# Add reaction-specific information
for i,r in enumerate(tqdm(model.reactions)):
    r.build_reaction_from_string(rxns['Reaction Formula'][i])
    r.name = rxns['Reaction Name'][i]
    r.subsystem = rxns['Subsystem'][i]
    if not (pd.isna(rxns['GPR_iCHO3K'][i]) or rxns['GPR_iCHO3K'][i] == ''):
        r.gene_reaction_rule = str(rxns['GPR_iCHO3K'][i])
    r.lower_bound = float(rxns_attributes['Lower bound'][i])
    r.upper_bound = float(rxns_attributes['Upper bound'][i])
    r.annotation['confidence_score'] = str(rxns['Conf. Score'][i])
    r.annotation['molwt'] = str(rxns_attributes['Mol wt'][i])
    r.annotation['kcat_f'] = str(rxns_attributes['kcat_forward'][i])
    r.annotation['kcat_b'] = str(rxns_attributes['kcat_backward'][i])

# Add Boundary Reactions
dr = []
for _, row in boundary_rxns.iterrows():
    r = Reaction(row['Reaction'])
    dr.append(r)    
model.add_reactions(dr)

boundary_rxns_dict = boundary_rxns.set_index('Reaction').to_dict()
boundary_rxns_dict

for i,r in enumerate(tqdm(model.reactions)):
    if r in dr:
        r.build_reaction_from_string(boundary_rxns_dict['Reaction Formula'][r.id])
        r.name = boundary_rxns_dict['Reaction Name'][r.id]
        r.subsystem = boundary_rxns_dict['Subsystem'][r.id]
        r.lower_bound = float(boundary_rxns_dict['Lower bound'][r.id])
        r.upper_bound = float(boundary_rxns_dict['Upper bound'][r.id])
        r.annotation['confidence_score'] = str(1)

# Add information for each metabolite
metabolites_dict = metabolites.set_index('BiGG ID').to_dict('dict')
for met in model.metabolites:
    try:
        met.name = metabolites_dict['Name'][f'{met}']
        met.formula = metabolites_dict['Formula'][f'{met}']
        met.compartment = metabolites_dict['Compartment'][f'{met}'].split(' - ')[0]
        try:
            met.charge = int(metabolites_dict['Charge'][f'{met}'])
        except (ValueError, TypeError):
            print(f'{met} doesnt have charge')
    except (KeyError):
        print('----------------------------')
        print(f'{met} doesnt exist in the df')
        print('----------------------------')

# Add CHO gene symbols using the same string Entrez IDs as the gene rules.
gene_names = genes_df.set_index('Gene Entrez ID')['Gene Symbol'].dropna().to_dict()
for gene in model.genes:
    if gene.id in gene_names:
        gene.name = gene_names[gene.id]

# Set biomass objective function and save the model
name  = 'CHO-Generic'  # OPTIONS: 'CHO-S', 'CHO-Generic', 'CHO-Prod-Generic'
if name == 'CHO-Generic':
    model.objective = 'biomass_cho'
elif name == 'CHO-S':
    model.objective = 'biomass_cho_s'
elif name == 'CHO-Prod-Generic':
    model.objective = 'biomass_cho_prod'
else:
    raise ValueError(f"Unrecognized model name: {name}")

# Export the full reconstruction before the exclusions used in the unblocked release.
suffix = name.lower().replace('-', '_')
write_sbml_model(model, f'../iCHO3K/Model/iCHO3K_{suffix}.xml')
save_json_model(model, f'../iCHO3K/Model/iCHO3K_{suffix}.json')
save_matlab_model(model, f'../iCHO3K/Model/iCHO3K_{suffix}.mat')

# Apply the same reviewed exclusions as section 2.1 of the builder notebook.
exclusions = pd.read_csv('../iCHO3K/Dataset/build_exclusions.tsv', sep='\t')
model.remove_reactions(exclusions['reaction_id'].tolist(), remove_orphans=True)

```
---

## Pre-process iCHO3K for context-specific model generation
```python

from cobra.flux_analysis import find_blocked_reactions, flux_variability_analysis

## Step 1: Identify blocked reactions

for rxn in model.boundary:
    if rxn.id.startswith("EX_"):
        rxn.bounds = (-1000,1000)
    if rxn.id.startswith("SK_"):
        rxn.bounds = (-1000,1000)
    if rxn.id.startswith("DM_"):
        rxn.bounds = (0,1000)

# Select a solver available in your environment, e.g. 'glpk' or 'gurobi'.
model.solver = 'glpk'
blocked_reactions = find_blocked_reactions(model)

## Step 2: Remove blocked reactions from the model

model_unblocked = model.copy()
blocked_reaction_objects = [model_unblocked.reactions.get_by_id(rxn_id) for rxn_id in blocked_reactions]
model_unblocked.remove_reactions(blocked_reaction_objects, remove_orphans=True)
print(f"Removed {len(blocked_reaction_objects)} blocked reactions from the model.")

## Step 3: Set the bounds for context-specific model generation

for rxn in model_unblocked.boundary:
        
    # Models that are forced to secrete ethanol are not feasible
    if rxn.id == 'EX_etoh_e':
        rxn.bounds = (-1,1)
        continue
    
    # Keep boundaries open for essential metabolites
    if rxn.id == 'EX_h2o_e':
        rxn.bounds = (-1000,1000)
        continue
    if rxn.id == 'EX_h_e':
        rxn.bounds = (-1000,1000)
        continue
    if rxn.id == 'EX_o2_e':
        rxn.bounds = (-1000,1000)
        continue
    if rxn.id == 'EX_hco3_e':
        rxn.bounds = (-1000,1000)
        continue
    if rxn.id == 'EX_so4_e':
        rxn.bounds = (-1000,1000)
        continue
    if rxn.id == 'EX_pi_e':
        rxn.bounds = (-1000,1000)
        continue

    # Boundaries from Sink reactions on iCHO_v1 (100 times lower)
    if rxn.id == 'SK_Asn_X_Ser_Thr_r':
        rxn.bounds = (-0.001,1000)
        continue
    if rxn.id == 'SK_Tyr_ggn_c':
        rxn.bounds = (-0.001,1000)
        continue
    if rxn.id == 'SK_Ser_Thr_g':
        rxn.bounds = (-0.001,1000)
        continue
    if rxn.id == 'SK_pre_prot_r':
        rxn.bounds = (-0.001,1000)
        continue
    
    # Close uptake rates for the rest of the boundaries
    if rxn.id.startswith("EX_"):
        rxn.bounds = (0,1000) 
    if rxn.id.startswith("SK_"):
        rxn.bounds = (0,1000)
    if rxn.id.startswith("DM_"):
        rxn.bounds = (0,1000)

##### ----- Save iCHO3K unblocked version ----- #####

# XML
model_name_xml = f'../iCHO3K/Model/iCHO3K_{suffix}_unblocked.xml' 
write_sbml_model(model_unblocked, model_name_xml)

# JSON, because the sbml doesnt save the subsystems
model_name_json = f'../iCHO3K/Model/iCHO3K_{suffix}_unblocked.json' 
save_json_model(model_unblocked, model_name_json)

# MATLAB
model_name_matlab = f'../iCHO3K/Model/iCHO3K_{suffix}_unblocked.mat' 
save_matlab_model(model_unblocked, model_name_matlab)

```

## Reproducing key analyses

Many figures in **Analyses/** and the accompanying publication (https://doi.org/10.1016/j.cels.2026.101574) were generated from notebooks in **Python/**:

- **Reconstruction comparisons and Gene Essentiality Analysis** →  
  *Python/*`Comparison of Metabolic Reconstructions.ipynb` → *Analyses/recons_comparisons/*
- **Subsystem coverage & sunbursts** →  
  [Computational Tests, section 1](Python/Computational%20Tests.ipynb#subsystems) · [Published figures](Analyses/subsystem_overview/)
- **Topology & t-SNE** →  
  [Computational Tests, section 4](Python/Computational%20Tests.ipynb#tSNE) · [Published figures](Analyses/tSNE/)
- **Growth rate prediction (WT vs ZeLa)** →  
  [Computational Tests, section 5](Python/Computational%20Tests.ipynb#pFBA) · [Published figures](Analyses/growth_rate_pred/)

To regenerate the WT and ZeLa exchange-rate inputs from the culture workbooks, run [Calculate specific rates](Python/Calculate_specific_rates.ipynb). Its default assay selection reproduces the deposited rates, and the notebook writes new files under `Analyses/data_preprocessing/specific_rates/`.

Section 5 uses the distributed parent model by default. Set `model_source = "published"` in that section to run the deposited WT and ZeLa reduced models. Record the repository revision and package versions when comparing results across releases.

---

## Data & provenance

Curated inputs and derived artifacts are organized under **Data/**. Key elements:

- **WT & ZeLa context-specific models** → `Data/Context_specific_models/`
- **Experimentally validated CHO essential genes** → `Data/Gene_Essentiality/`  
- **GPR from Recon3D to CHO mapping** → `Data/GPR_Mapping/`   
- **Metabolite Curation Files** → `Data/Metabolites/`  
- **Source reconstruction datasets and models** → `Data/Reconciliation/`
- **ZeLa vs WT Fed-batch Process Raw Data** → `Data/ZeLa Data/`
- **ZeLa vs WT Fed-batch Process pre-processed Data** → `Data/Uptake_Secretion_Rates/`
  
---

## Model formats & I/O
> The models in `iCHO3K/Model/` are the **unblocked** iCHO3K variants (blocked reactions removed; boundaries configured for context-specific extraction such as mCADRE).  
> To generate the **full** iCHO3K model directly from the Excel dataset, see [Create iCHO3K Model](#create-icho3k-model).
- **Excel**: Final iCHO3K set of reactions, genes and metabolites lives in `iCHO3K/Dataset` for inspection and conversion.
- **COBRApy (JSON / SBML)**
  ```python
  import cobra

  # JSON
  m_json = cobra.io.load_json_model("iCHO3K/Model/iCHO3K_cho_generic_unblocked.json")

  # SBML
  m_sbml = cobra.io.read_sbml_model("iCHO3K/Model/iCHO3K_cho_generic_unblocked.xml")
  ```
---

## Solvers & performance tips

- **LP/QP solvers:** GLPK (free), CPLEX/Gurobi (commercial, academic licenses). Set via COBRApy:
  ```python
  import cobra
  cobra.Configuration().solver = "glpk"  # or "gurobi", "cplex"
  ```
- **Speed:** Prefer commercial solvers for large sampling tasks; reduce model size using context-specific models; cache solutions where possible.
- **Numerics:** Tighten feasibility/optimality tolerances for sensitive analyses.

---

## Contributing

Contributions are welcome!

1. **Issues**: Report bugs, request features, or flag data discrepancies.  
2. **PRs**: Use feature branches; include a clear description, minimal reproducible example or notebook, and updated docs.  
3. **Style**: PEP 8 for Python; strip heavy notebook outputs before committing.  
4. **Data**: Avoid committing large binaries; use **Git LFS** or attach to Releases/Zenodo.

If contributing new datasets or model variants, please include:
- Data dictionary (column descriptions, units)
- Provenance (source links/versions)
- Minimal script/notebook to regenerate derived artifacts

---

## Citing

If you use **iCHO3K** or materials from this repository, please cite the **Cell Systems article**:

Di Giusto, P., Choi, D.-H., Antonakoudis, A., *et al.* (2026). *A community reconstruction of Chinese hamster metabolism and structural systems biology elucidate metabolic rewiring in lactate-free CHO cells.* **Cell Systems, 17**(6), 101574. https://doi.org/10.1016/j.cels.2026.101574

---

## License

Except where otherwise noted, the iCHO3K models, datasets, documentation, figures, and other original non-software materials in this repository are licensed under the [Creative Commons Attribution 4.0 International License (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/).

When sharing or adapting these materials, please credit the iCHO3K contributors, cite the publication in [Citing](#citing), link to this repository and the license, and indicate whether changes were made.

Source code and third-party materials are not covered by this CC license unless expressly stated otherwise; they remain subject to their respective license terms and attribution requirements.

---

## Maintainers & contact

- **Pablo Di Giusto** — pdigiusto@health.ucsd.edu · pablodigiusto91@gmail.com  
  Systems Biology & Cell Engineering Lab (Lewis Lab), University of Georgia

---

## Acknowledgments

We thank the iCHO3K community contributors and collaborators. This work builds upon public resources: iCHO1766, iCHO2101, iCHO2291, iCHO2441, Recon3D, Human-GEM, BiGG, MetaNetX, Rhea, UniProt, BRENDA, and others referenced throughout the notebooks and the manuscript.

---

## FAQ / Troubleshooting

**I see *.gitattributes* LFS pointers instead of files.**  
Run:
```bash
git lfs install
git lfs pull
```

**Solver not found / poor performance.**  
Install an LP solver (GLPK works; Gurobi/CPLEX recommended for speed). Set `cobra.Configuration().solver = "gurobi"` once installed.

**Model won’t optimize (infeasible).**  
- Harmonize exchange bounds across conditions.
- Check blocked reactions / dead-end metabolites.
- For comparative runs (WT vs ZeLa), ensure identical media constraints.

**Notebook paths are wrong.**  
Edit the first “Paths & Environment” cell—most notebooks expose a single place to set root paths.
