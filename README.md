# TeikoOA — Immune Cell Population Analysis

Clinical trial analysis tool for Bob Loblaw at Loblaw Bio.  
Explores how miraclib affects immune cell populations across patient cohorts.

---

## Dashboard

Run locally with `make dashboard` (see instructions below), then open `http://localhost:8501`.

---

## Setup & Execution

**Requirements:** Python 3.10+, pip

```bash
# 1. Install dependencies
make setup

# 2. Run the full data pipeline (load DB + generate all outputs)
make pipeline

# 3. Launch the interactive dashboard
make dashboard
```

All outputs are written to `outputs/`:

| File | Contents |
|------|----------|
| `cell_counts.db` | SQLite database |
| `outputs/summary_table.csv` | Part 2 — per-sample per-population relative frequencies |
| `outputs/boxplot_responders.png` | Part 3 — boxplot comparing responders vs non-responders |
| `outputs/stats_report.txt` | Part 3 — Mann-Whitney U significance results |
| `outputs/stats_table.csv` | Part 3 — stats table (CSV) |
| `outputs/subset_overview.txt` | Part 4 — subset counts and average B-cell answer |

---

## Relational Database Schema

```
projects
  project_id  TEXT  PK

subjects
  subject_id  TEXT  PK
  project_id  TEXT  FK → projects
  condition   TEXT          -- melanoma / carcinoma / healthy
  age         INTEGER
  sex         TEXT          -- M / F
  treatment   TEXT          -- miraclib / phauximab / none
  response    TEXT          -- yes / no / ''

samples
  sample_id                 TEXT  PK
  subject_id                TEXT  FK → subjects
  sample_type               TEXT  -- PBMC / WB
  time_from_treatment_start INTEGER

cell_counts
  sample_id   TEXT  PK  FK → samples
  b_cell      INTEGER
  cd8_t_cell  INTEGER
  cd4_t_cell  INTEGER
  nk_cell     INTEGER
  monocyte    INTEGER
```

### Design rationale

**Why this decomposition?**

The schema follows 3NF — each fact is stored exactly once, in the table it logically belongs to:

- `projects` is a lookup table that could grow to hold project-level metadata (sponsor, phase, indication portfolio) without touching any other table.
- `subjects` is separated from samples because all demographic and trial attributes (age, sex, condition, treatment, response) are fixed per individual and would otherwise be repeated once per sample per time point — a denormalized waste that also creates update-anomaly risk.
- `samples` is its own entity because a single subject contributes multiple samples over time and across sample types (PBMC, WB). Decoupling them allows queries like "all PBMC samples at day 7" without touching cell count data.
- `cell_counts` is separated from `samples` on purpose: as the panel grows (e.g., new cell types added mid-trial) the table can be altered or a new `cell_counts_v2` created without touching the sample-level metadata. It also keeps row width predictable for columnar storage if you migrate to Parquet/DuckDB.

**Indexes** are placed on `subjects(project_id)`, `samples(subject_id)`, and `samples(sample_type, time_from_treatment_start)` — the three join/filter patterns used in every Part 3 and Part 4 query.

**Scaling to hundreds of projects / thousands of samples / varied analytics:**

| Scale concern | How this schema handles it |
|---|---|
| More projects | `projects` grows; `subjects` just adds rows with the new `project_id`. No schema change. |
| More subjects / samples | All tables grow row-wise only. Foreign keys keep integrity. |
| New cell populations | Add a column to `cell_counts` (or a new table for flexible panels). Existing queries still work. |
| Multiple sample types | `sample_type` column already normalises this. |
| Longitudinal analytics | `time_from_treatment_start` is an integer on `samples` — range queries are index-friendly. |
| Multi-modal data (RNA, protein) | Add sibling tables (`rna_counts`, `protein_levels`) that FK to `samples`. The subject/sample core remains unchanged. |
| Cloud / warehouse migration | The four-table layout maps directly to Snowflake/BigQuery star-schema patterns with minimal refactoring. |

---

## Code Structure

```
TeikoOA/
├── cell-count.csv          raw input data
├── load_data.py            Part 1 — schema init + CSV ingestion
├── analysis.py             Parts 2–4 — analysis, plots, reports
├── dashboard.py            Streamlit interactive dashboard
├── requirements.txt        Python dependencies
├── Makefile                setup / pipeline / dashboard targets
├── outputs/
│   ├── summary_table.csv
│   ├── boxplot_responders.png
│   ├── stats_report.txt
│   ├── stats_table.csv
│   └── subset_overview.txt
└── README.md
```

### Why this structure?

**`load_data.py` is isolated from analysis.** The two responsibilities — building the database and querying it — change for different reasons. If the schema evolves, only `load_data.py` needs updating; the analysis layer reads whatever the DB exposes via SQL.

**`analysis.py` is a single-pass pipeline.** It runs Parts 2 → 3 → 4 in sequence with explicit data dependencies (Part 3 reuses the summary table from Part 2). Results are written to `outputs/` as flat files so they can be inspected or version-controlled independent of the dashboard.

**`dashboard.py` reads the DB directly** (not the CSV outputs) via cached `@st.cache_data` queries, so the dashboard always reflects the current DB state. The sidebar filters apply globally across all tabs using Streamlit session state.

**No shared mutable state.** Each script is independently runnable (`python load_data.py`, `python analysis.py`, `streamlit run dashboard.py`). The Makefile sequences them correctly for CI/grading.

---

## Key Findings

### Part 3 — Responders vs Non-responders (melanoma · miraclib · PBMC)

| Population | Mean % (resp) | Mean % (non-resp) | p-value | Significant |
|---|---|---|---|---|
| B cell | 9.80 | 10.00 | 0.056 | No |
| CD8 T cell | 24.88 | 24.94 | 0.639 | No |
| **CD4 T cell** | **30.54** | **29.90** | **0.013** | **Yes** |
| NK cell | 14.84 | 15.07 | 0.121 | No |
| Monocyte | 19.94 | 20.08 | 0.163 | No |

CD4 T cells show a statistically significant higher relative frequency in responders (Mann-Whitney U, p = 0.013), suggesting CD4 T-cell abundance at time of sampling may be a predictive marker for miraclib response.

### Part 4 — Baseline Melanoma PBMC Miraclib Subset

- **Total baseline samples:** 656
- **Samples per project:** prj1 = 384, prj3 = 272
- **Responders / Non-responders:** 331 / 325
- **Males / Females:** 344 / 312
- **Average B-cell count (melanoma males, responders, time = 0):** **10401.28**
