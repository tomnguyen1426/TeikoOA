import os
import sqlite3

import matplotlib
matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import pandas as pd
from scipy import stats
import streamlit as st

DB_PATH = "cell_counts.db"
POPULATIONS = ["b_cell", "cd8_t_cell", "cd4_t_cell", "nk_cell", "monocyte"]
POP_LABELS  = {p: p.replace("_", " ").title() for p in POPULATIONS}

st.set_page_config(
    page_title="TeikoOA — Cell Count Dashboard",
    page_icon="🔬",
    layout="wide",
)


@st.cache_resource
def get_conn():
    if not os.path.exists(DB_PATH):
        st.error(f"Database not found at {DB_PATH}. Run `python load_data.py` first.")
        st.stop()
    conn = sqlite3.connect(DB_PATH, check_same_thread=False)
    return conn


@st.cache_data
def load_summary() -> pd.DataFrame:
    conn = get_conn()
    query = """
        SELECT
            s.sample_id   AS sample,
            sub.project_id,
            sub.condition,
            sub.treatment,
            sub.response,
            sub.sex,
            s.sample_type,
            s.time_from_treatment_start,
            cc.b_cell, cc.cd8_t_cell, cc.cd4_t_cell, cc.nk_cell, cc.monocyte
        FROM samples s
        JOIN subjects   sub ON sub.subject_id  = s.subject_id
        JOIN cell_counts cc ON cc.sample_id    = s.sample_id
    """
    wide = pd.read_sql_query(query, conn)
    wide["total_count"] = wide[POPULATIONS].sum(axis=1)
    for pop in POPULATIONS:
        wide[f"{pop}_pct"] = wide[pop] / wide["total_count"] * 100
    return wide


@st.cache_data
def build_long_summary(wide: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for _, r in wide.iterrows():
        for pop in POPULATIONS:
            rows.append({
                "sample":      r["sample"],
                "project_id":  r["project_id"],
                "condition":   r["condition"],
                "treatment":   r["treatment"],
                "response":    r["response"],
                "sex":         r["sex"],
                "sample_type": r["sample_type"],
                "time_from_treatment_start": r["time_from_treatment_start"],
                "total_count": int(r["total_count"]),
                "population":  pop,
                "count":       int(r[pop]),
                "percentage":  round(r[f"{pop}_pct"], 4),
            })
    return pd.DataFrame(rows)


def sidebar_filters(wide: pd.DataFrame):
    st.sidebar.header("Global Filters")
    projects   = sorted(wide["project_id"].unique())
    conditions = sorted(wide["condition"].unique())
    treatments = sorted(wide["treatment"].unique())
    s_types    = sorted(wide["sample_type"].unique())

    sel_proj  = st.sidebar.multiselect("Project",     projects,   default=projects)
    sel_cond  = st.sidebar.multiselect("Condition",   conditions, default=conditions)
    sel_treat = st.sidebar.multiselect("Treatment",   treatments, default=treatments)
    sel_stype = st.sidebar.multiselect("Sample type", s_types,    default=s_types)

    mask = (
        wide["project_id"].isin(sel_proj)
        & wide["condition"].isin(sel_cond)
        & wide["treatment"].isin(sel_treat)
        & wide["sample_type"].isin(sel_stype)
    )
    return wide[mask]


def tab_overview(wide: pd.DataFrame, long: pd.DataFrame) -> None:
    st.header("Part 2 — Data Overview: Cell Population Frequencies")

    st.subheader("Summary statistics")
    pct_cols = [f"{p}_pct" for p in POPULATIONS]
    display = wide[["sample", "project_id", "condition", "treatment",
                     "sample_type", "time_from_treatment_start",
                     "total_count"] + pct_cols].copy()
    display.columns = (
        ["Sample", "Project", "Condition", "Treatment",
         "Sample type", "Time (days)", "Total cells"]
        + [POP_LABELS[p] + " %" for p in POPULATIONS]
    )
    st.dataframe(display, use_container_width=True, height=320)

    st.subheader("Average relative frequency by condition & treatment")
    agg = (
        long.groupby(["condition", "treatment", "population"])["percentage"]
        .mean()
        .reset_index()
        .rename(columns={"percentage": "mean_pct"})
    )
    pivot = agg.pivot_table(
        index=["condition", "treatment"], columns="population", values="mean_pct"
    ).round(2)
    st.dataframe(pivot, use_container_width=True)

    st.subheader("Distribution of cell populations (filtered cohort)")
    fig, axes = plt.subplots(1, len(POPULATIONS), figsize=(16, 4))
    for ax, pop in zip(axes, POPULATIONS):
        ax.hist(long[long["population"] == pop]["percentage"], bins=30, color="#4C9BE8", edgecolor="white")
        ax.set_title(POP_LABELS[pop], fontsize=10)
        ax.set_xlabel("% of total")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    fig.suptitle("Relative frequency distributions", fontsize=12)
    fig.tight_layout()
    st.pyplot(fig)
    plt.close(fig)


def tab_statistics(wide: pd.DataFrame, long: pd.DataFrame) -> None:
    st.header("Part 3 — Statistical Analysis: Responders vs Non-responders")
    st.markdown(
        "**Cohort:** Melanoma patients · Miraclib treatment · PBMC samples  "
        "  \n**Test:** Two-sided Mann-Whitney U  (α = 0.05)"
    )

    resp_long = long[
        (long["condition"]   == "melanoma")
        & (long["treatment"] == "miraclib")
        & (long["sample_type"] == "PBMC")
        & (long["response"].isin(["yes", "no"]))
    ].copy()

    if resp_long.empty:
        st.warning("No data matches the responder filter. Check sidebar filters.")
        return

    colors = {"yes": "#4C9BE8", "no": "#E8714C"}
    labels = {"yes": "Responders", "no": "Non-responders"}

    fig, axes = plt.subplots(1, len(POPULATIONS), figsize=(16, 5))
    for ax, pop in zip(axes, POPULATIONS):
        sub = resp_long[resp_long["population"] == pop]
        data_yes = sub[sub["response"] == "yes"]["percentage"].values
        data_no  = sub[sub["response"] == "no"]["percentage"].values
        bp = ax.boxplot(
            [data_yes, data_no],
            patch_artist=True,
            widths=0.5,
            medianprops=dict(color="black", linewidth=2),
        )
        bp["boxes"][0].set_facecolor(colors["yes"])
        bp["boxes"][1].set_facecolor(colors["no"])
        ax.set_title(POP_LABELS[pop], fontsize=11)
        ax.set_xticks([1, 2])
        ax.set_xticklabels(["Resp.", "Non-resp."], fontsize=9)
        ax.set_ylabel("Relative frequency (%)" if pop == POPULATIONS[0] else "")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    patches = [
        mpatches.Patch(color=colors["yes"], label=labels["yes"]),
        mpatches.Patch(color=colors["no"],  label=labels["no"]),
    ]
    fig.legend(handles=patches, loc="upper right", fontsize=10)
    fig.suptitle(
        "Cell population frequencies: Responders vs Non-responders\n(Melanoma · Miraclib · PBMC)",
        fontsize=13,
    )
    fig.tight_layout(rect=[0, 0, 0.88, 1])
    st.pyplot(fig)
    plt.close(fig)

    st.subheader("Significance testing")
    records = []
    for pop in POPULATIONS:
        sub = resp_long[resp_long["population"] == pop]
        yes = sub[sub["response"] == "yes"]["percentage"].values
        no  = sub[sub["response"] == "no"]["percentage"].values
        u_stat, p = stats.mannwhitneyu(yes, no, alternative="two-sided")
        records.append({
            "Population":           POP_LABELS[pop],
            "N responders":         len(yes),
            "N non-responders":     len(no),
            "Mean % (resp)":        round(float(yes.mean()), 2),
            "Mean % (non-resp)":    round(float(no.mean()), 2),
            "Mann-Whitney U":       round(u_stat, 1),
            "p-value":              round(p, 6),
            "Significant (p<0.05)": "✅ Yes" if p < 0.05 else "❌ No",
        })

    stat_df = pd.DataFrame(records)
    st.dataframe(stat_df, use_container_width=True)

    sig_pops = stat_df[stat_df["Significant (p<0.05)"] == "✅ Yes"]["Population"].tolist()
    if sig_pops:
        st.success(f"Significant populations (p < 0.05): **{', '.join(sig_pops)}**")
    else:
        st.info("No populations reached statistical significance at p < 0.05.")


def tab_subset(wide: pd.DataFrame) -> None:
    st.header("Part 4 — Subset Analysis: Baseline Melanoma PBMC Miraclib")

    subset = wide[
        (wide["condition"]   == "melanoma")
        & (wide["treatment"] == "miraclib")
        & (wide["sample_type"] == "PBMC")
        & (wide["time_from_treatment_start"] == 0)
    ].copy()

    if subset.empty:
        st.warning("No samples match the baseline subset filter.")
        return

    st.metric("Total baseline samples", len(subset))

    col1, col2, col3 = st.columns(3)

    with col1:
        st.subheader("Samples per project")
        proj_counts = subset.groupby("project_id").size().reset_index(name="n_samples")
        st.dataframe(proj_counts, use_container_width=True)

    unique_subj = subset.drop_duplicates("sample")

    with col2:
        st.subheader("Response (unique subjects)")
        resp_counts = unique_subj["response"].value_counts().reset_index()
        resp_counts.columns = ["Response", "Count"]
        resp_counts["Response"] = resp_counts["Response"].map(
            {"yes": "Responder", "no": "Non-responder", "": "Unknown"}
        )
        st.dataframe(resp_counts, use_container_width=True)

    with col3:
        st.subheader("Sex (unique subjects)")
        sex_counts = unique_subj["sex"].value_counts().reset_index()
        sex_counts.columns = ["Sex", "Count"]
        sex_counts["Sex"] = sex_counts["Sex"].map({"M": "Male", "F": "Female"})
        st.dataframe(sex_counts, use_container_width=True)

    avg_subset = subset[(subset["sex"] == "M") & (subset["response"] == "yes")]
    avg_bcell = avg_subset["b_cell"].mean() if not avg_subset.empty else float("nan")

    st.subheader("Average B-cell count")
    st.markdown("**Melanoma males · Responders · Baseline (time = 0)**")
    st.metric("Avg B-cell count", f"{avg_bcell:.2f}")

    st.subheader("Raw subset data")
    display_cols = [
        "sample", "project_id", "condition", "treatment", "response", "sex",
        "sample_type", "time_from_treatment_start", "total_count",
        "b_cell", "cd8_t_cell", "cd4_t_cell", "nk_cell", "monocyte",
    ]
    st.dataframe(subset[display_cols], use_container_width=True)


def main() -> None:
    st.title("🔬 TeikoOA — Immune Cell Population Dashboard")
    st.markdown(
        "Interactive analysis of cell counts from Bob Loblaw's clinical trial "
        "(Loblaw Bio). Use the **sidebar** to apply global filters."
    )

    wide = load_summary()
    wide_filtered = sidebar_filters(wide)
    long_filtered = build_long_summary(wide_filtered)

    tab1, tab2, tab3 = st.tabs([
        "📊 Part 2 — Data Overview",
        "📈 Part 3 — Statistical Analysis",
        "🔍 Part 4 — Subset Analysis",
    ])

    with tab1:
        tab_overview(wide_filtered, long_filtered)
    with tab2:
        tab_statistics(wide_filtered, long_filtered)
    with tab3:
        tab_subset(wide_filtered)


if __name__ == "__main__":
    main()
