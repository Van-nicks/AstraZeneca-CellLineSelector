# CellLineSelector

CellLineSelector ranks cancer cell lines for a researcher's genes of interest and shows the
evidence behind each result. It combines expression, protein, mutation, copy-number, dependency,
and fusion evidence across roughly 2,100 cell lines. A RAG assistant supports result narration,
methodology questions, and literature search.

## My contributions

I independently built the data-preprocessing pipeline, implemented the knowledge-graph and RAG
components, and packaged and deployed the complete application on AWS. This included getting the
frontend, graph-backed features, and NVIDIA-powered AI narration working together in the deployed
application.

## Status and reproducibility

The AWS deployment used a university-provided account, which is no longer accessible. As a result,
there is no live demo and I cannot currently inspect or operate the historical deployment. The
deployment was completed using that account's AWS environment; this repository does not contain
verified infrastructure-as-code or a repeatable deployment workflow. See
[Historical deployment](docs/DEPLOYMENT.md).

The public repository does **not** include the large source datasets. A fresh clone cannot run
the full preprocessing pipeline or application until the required files have been obtained from
their original providers and placed under `data/raw/` and `data/augmented/`. Those directories
are intentionally gitignored; do not commit dataset copies, generated tables, or credentials.
See [Data sources and setup](docs/DATA_SOURCES.md) for the required filenames, upstream portals,
and provenance caveats.

## Quick start (after obtaining the data)

1. Follow [Data sources and setup](docs/DATA_SOURCES.md) to obtain the source files and place them
   at the paths expected by `preprocessing/preprocess.py`.
2. Copy `.env.example` to `.env`. Set `NVIDIA_API_KEY` only if you want to use NVIDIA-backed
   assistant features. Do not commit `.env`.
3. Start the stack:

   ```bash
   docker compose up --build
   ```

The first run preprocesses the datasets and builds calibration and optional RAG artifacts.
The preprocessing step can require substantial memory; allocate at least 12 GB to Docker Desktop
if it is killed during the first run.

When startup completes:

- Frontend: <http://localhost:5173>
- Backend API: <http://localhost:8000> (`/health` and `/docs`)

## Local development

```bash
conda env create -f environment.yaml
conda activate az
python preprocessing/preprocess.py
```

The preprocessing command requires all input files described in
[`preprocessing/preprocess.py`](preprocessing/preprocess.py). The frontend can be developed
separately using the scripts in `frontend/package.json`; backend services and their requirements
are under `backend/`.

## Evaluation snapshot and limitations

`scoring/resources/estimand_results.json` records a control battery, not a blanket validation
claim. In that snapshot:

- The two known-negative EGFR/KRAS controls are marked `pass: false`.
- Random-gene-list controls and the shuffled-lineage null are marked as passing.
- The artifact reports `any_control_passed: true`, which does not mean every control passed.

These results need follow-up before making a broad claim that the ranking is validated. The
snapshot also depends on local source data that is not included here, so a fresh clone cannot
reproduce it without first obtaining the inputs.

## Project structure

- `preprocessing/` — input cleaning, identifier reconciliation, and derived data generation.
- `scoring/` — evidence aggregation, ranking, calibration, and score explanations.
- `rag/` — retrieval, knowledge graph, model-backed narration, and evaluation utilities.
- `backend/` — FastAPI services for genes, scoring, RAG, data, and research.
- `frontend/` — React + TypeScript research interface.
- `validation/` — comparisons against independent published datasets.
- `eda/` — exploratory notebooks; not part of the runtime pipeline.
- `deploy/` — container pipeline entrypoint for preprocessing and generated artifacts; not AWS
  infrastructure-as-code.

## Data handling

All data inputs and generated datasets are excluded from Git. Source files remain subject to the
terms of their respective providers; review the applicable release license before downloading,
redistributing, or publishing derived data. See [docs/DATA_SOURCES.md](docs/DATA_SOURCES.md).
