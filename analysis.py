import os
import sqlite3

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import pandas as pd
from scipy import stats

DB_PATH = "cell_counts.db"
OUT_DIR = "outputs"
POPULATIONS = ["b_cell", "cd8_t_cell", "cd4_t_cell", "nk_cell", "monocyte"]


def get_conn() -> sqlite3.Connection:
    if not os.path.exists(DB_PATH):
        raise FileNotFoundError(f"{DB_PATH} not found — run load_data.py first.")
    conn = sqlite3.connect(DB_PATH)
    conn.row_factory = sqlite3.Row
    return conn


def ensure_output_dir() -> None:
    os.makedirs(OUT_DIR, exist_ok=True)


def build_summary_table(conn: sqlite3.Connection) -> pd.DataFrame:
    query = """
        SELECT
            s.sample_id  AS sample,
            cc.b_cell, cc.cd8_t_cell, cc.cd4_t_cell, cc.nk_cell, cc.monocyte
        FROM samples s
        JOIN cell_counts cc ON cc.sample_id = s.sample_id
    """
    wide = pd.read_sql_query(query, conn)
    wide["total_count"] = wide[POPULATIONS].sum(axis=1)

    rows = []
    for _, r in wide.iterrows():
        for pop in POPULATIONS:
            rows.append(
                {
                    "sample": r["sample"],
                    "total_count": int(r["total_count"]),
                    "population": pop,
                    "count": int(r[pop]),
                    "percentage": round(r[pop] / r["total_count"] * 100, 4),
                }
            )

    return pd.DataFrame(rows)


def build_responder_df(conn: sqlite3.Connection, summary: pd.DataFrame) -> pd.DataFrame:
    meta_query = """
        SELECT s.sample_id AS sample, sub.response
        FROM samples s
        JOIN subjects sub ON sub.subject_id = s.subject_id
        WHERE sub.condition  = 'melanoma'
          AND sub.treatment  = 'miraclib'
          AND s.sample_type  = 'PBMC'
          AND sub.response  IN ('yes', 'no')
    """
    meta = pd.read_sql_query(meta_query, conn)
    return summary.merge(meta, on="sample")


def run_statistics(resp_df: pd.DataFrame) -> pd.DataFrame:
    records = []
    for pop in POPULATIONS:
        sub = resp_df[resp_df["population"] == pop]
        yes = sub[sub["response"] == "yes"]["percentage"].values
        no  = sub[sub["response"] == "no"]["percentage"].values
        stat, p = stats.mannwhitneyu(yes, no, alternative="two-sided")
        records.append(
            {
                "population": pop,
                "n_responders": len(yes),
                "n_non_responders": len(no),
                "median_responders": round(float(yes.mean()), 3),
                "median_non_responders": round(float(no.mean()), 3),
                "mannwhitney_U": round(stat, 2),
                "p_value": round(p, 6),
                "significant_p05": p < 0.05,
            }
        )
    return pd.DataFrame(records)


def plot_boxplots(resp_df: pd.DataFrame, out_path: str) -> None:
    fig, axes = plt.subplots(1, len(POPULATIONS), figsize=(16, 5), sharey=False)
    colors = {"yes": "#4C9BE8", "no": "#E8714C"}
    labels = {"yes": "Responders", "no": "Non-responders"}

    for ax, pop in zip(axes, POPULATIONS):
        sub = resp_df[resp_df["population"] == pop]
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

        ax.set_title(pop.replace("_", " ").title(), fontsize=11)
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
        "Cell population frequencies: Responders vs Non-responders\n"
        "(Melanoma · Miraclib · PBMC)",
        fontsize=13,
    )
    fig.tight_layout(rect=[0, 0, 0.88, 1])
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Boxplot saved → {out_path}")


def write_stats_report(stat_df: pd.DataFrame, out_path: str) -> None:
    lines = [
        "=" * 70,
        "Part 3 — Statistical Analysis: Responders vs Non-responders",
        "Melanoma patients · Miraclib treatment · PBMC samples",
        "Test: two-sided Mann-Whitney U  (α = 0.05)",
        "=" * 70,
        "",
    ]
    for _, row in stat_df.iterrows():
        sig = "*** SIGNIFICANT ***" if row["significant_p05"] else "not significant"
        lines += [
            f"Population : {row['population']}",
            f"  N (resp / non-resp)  : {row['n_responders']} / {row['n_non_responders']}",
            f"  Mean % (resp)        : {row['median_responders']}",
            f"  Mean % (non-resp)    : {row['median_non_responders']}",
            f"  Mann-Whitney U       : {row['mannwhitney_U']}",
            f"  p-value              : {row['p_value']}",
            f"  Conclusion           : {sig}",
            "",
        ]
    with open(out_path, "w") as fh:
        fh.write("\n".join(lines))
    print(f"Stats report saved → {out_path}")
    print("\n".join(lines))


def run_subset_analysis(conn: sqlite3.Connection, summary: pd.DataFrame) -> None:
    out_path = os.path.join(OUT_DIR, "subset_overview.txt")

    baseline_query = """
        SELECT
            s.sample_id,
            sub.subject_id,
            sub.project_id,
            sub.response,
            sub.sex,
            s.time_from_treatment_start
        FROM samples s
        JOIN subjects sub ON sub.subject_id = s.subject_id
        WHERE sub.condition  = 'melanoma'
          AND sub.treatment  = 'miraclib'
          AND s.sample_type  = 'PBMC'
          AND s.time_from_treatment_start = 0
    """
    baseline = pd.read_sql_query(baseline_query, conn)

    samples_per_project = baseline.groupby("project_id")["sample_id"].count().to_dict()

    unique_subjects = baseline.drop_duplicates("subject_id")
    response_counts = unique_subjects["response"].value_counts().to_dict()
    sex_counts      = unique_subjects["sex"].value_counts().to_dict()

    avg_query = """
        SELECT AVG(cc.b_cell) AS avg_b_cell
        FROM samples s
        JOIN subjects sub ON sub.subject_id = s.subject_id
        JOIN cell_counts cc ON cc.sample_id = s.sample_id
        WHERE sub.condition  = 'melanoma'
          AND sub.treatment  = 'miraclib'
          AND s.sample_type  = 'PBMC'
          AND s.time_from_treatment_start = 0
          AND sub.sex        = 'M'
          AND sub.response   = 'yes'
    """
    avg_b_cell = conn.execute(avg_query).fetchone()[0]

    lines = [
        "=" * 70,
        "Part 4 — Subset Analysis",
        "Filter: Melanoma · Miraclib · PBMC · Baseline (time = 0)",
        "=" * 70,
        "",
        f"Total samples in subset : {len(baseline)}",
        "",
        "Samples per project:",
    ]
    for proj, n in sorted(samples_per_project.items()):
        lines.append(f"  {proj}: {n} samples")

    lines += [
        "",
        "Subjects by response (unique subjects):",
        f"  Responders     : {response_counts.get('yes', 0)}",
        f"  Non-responders : {response_counts.get('no', 0)}",
        "",
        "Subjects by sex (unique subjects):",
        f"  Male   : {sex_counts.get('M', 0)}",
        f"  Female : {sex_counts.get('F', 0)}",
        "",
        "Average B-cell count — Melanoma males · Responders · Baseline:",
        f"  {avg_b_cell:.2f}",
        "",
    ]

    report = "\n".join(lines)
    with open(out_path, "w") as fh:
        fh.write(report)
    print(f"Subset overview saved → {out_path}")
    print(report)


def main() -> None:
    ensure_output_dir()
    conn = get_conn()

    try:
        print("Building summary table…")
        summary = build_summary_table(conn)
        summary_path = os.path.join(OUT_DIR, "summary_table.csv")
        summary.to_csv(summary_path, index=False)
        print(f"Summary table saved → {summary_path}  ({len(summary)} rows)")

        print("\nRunning statistical analysis…")
        resp_df  = build_responder_df(conn, summary)
        stat_df  = run_statistics(resp_df)
        plot_boxplots(resp_df, os.path.join(OUT_DIR, "boxplot_responders.png"))
        write_stats_report(stat_df, os.path.join(OUT_DIR, "stats_report.txt"))
        stat_df.to_csv(os.path.join(OUT_DIR, "stats_table.csv"), index=False)

        print("\nRunning subset analysis…")
        run_subset_analysis(conn, summary)

    finally:
        conn.close()


if __name__ == "__main__":
    main()
