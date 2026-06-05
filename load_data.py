import csv
import os
import sqlite3

DB_PATH = "cell_counts.db"
CSV_PATH = "cell-count.csv"

DDL = """
CREATE TABLE IF NOT EXISTS projects (
    project_id   TEXT PRIMARY KEY
);

CREATE TABLE IF NOT EXISTS subjects (
    subject_id   TEXT PRIMARY KEY,
    project_id   TEXT NOT NULL REFERENCES projects(project_id),
    condition    TEXT NOT NULL,
    age          INTEGER NOT NULL,
    sex          TEXT NOT NULL,
    treatment    TEXT NOT NULL,
    response     TEXT
);

CREATE TABLE IF NOT EXISTS samples (
    sample_id                   TEXT PRIMARY KEY,
    subject_id                  TEXT NOT NULL REFERENCES subjects(subject_id),
    sample_type                 TEXT NOT NULL,
    time_from_treatment_start   INTEGER NOT NULL
);

CREATE TABLE IF NOT EXISTS cell_counts (
    sample_id   TEXT PRIMARY KEY REFERENCES samples(sample_id),
    b_cell      INTEGER NOT NULL,
    cd8_t_cell  INTEGER NOT NULL,
    cd4_t_cell  INTEGER NOT NULL,
    nk_cell     INTEGER NOT NULL,
    monocyte    INTEGER NOT NULL
);

CREATE INDEX IF NOT EXISTS idx_subjects_project  ON subjects(project_id);
CREATE INDEX IF NOT EXISTS idx_samples_subject   ON samples(subject_id);
CREATE INDEX IF NOT EXISTS idx_samples_type_time ON samples(sample_type, time_from_treatment_start);
"""


def init_db(conn: sqlite3.Connection) -> None:
    conn.executescript(DDL)
    conn.commit()


def load_csv(conn: sqlite3.Connection, csv_path: str) -> None:
    projects_seen: set[str] = set()
    subjects_seen: set[str] = set()

    with open(csv_path, newline="") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            project_id = row["project"]
            subject_id = row["subject"]

            if project_id not in projects_seen:
                conn.execute(
                    "INSERT OR IGNORE INTO projects VALUES (?)", (project_id,)
                )
                projects_seen.add(project_id)

            if subject_id not in subjects_seen:
                conn.execute(
                    """
                    INSERT OR IGNORE INTO subjects
                        (subject_id, project_id, condition, age, sex, treatment, response)
                    VALUES (?, ?, ?, ?, ?, ?, ?)
                    """,
                    (
                        subject_id,
                        project_id,
                        row["condition"],
                        int(row["age"]),
                        row["sex"],
                        row["treatment"],
                        row["response"],
                    ),
                )
                subjects_seen.add(subject_id)

            conn.execute(
                """
                INSERT OR IGNORE INTO samples
                    (sample_id, subject_id, sample_type, time_from_treatment_start)
                VALUES (?, ?, ?, ?)
                """,
                (
                    row["sample"],
                    subject_id,
                    row["sample_type"],
                    int(row["time_from_treatment_start"]),
                ),
            )

            conn.execute(
                """
                INSERT OR IGNORE INTO cell_counts
                    (sample_id, b_cell, cd8_t_cell, cd4_t_cell, nk_cell, monocyte)
                VALUES (?, ?, ?, ?, ?, ?)
                """,
                (
                    row["sample"],
                    int(row["b_cell"]),
                    int(row["cd8_t_cell"]),
                    int(row["cd4_t_cell"]),
                    int(row["nk_cell"]),
                    int(row["monocyte"]),
                ),
            )

    conn.commit()
    print(f"Loaded {len(subjects_seen)} subjects across {len(projects_seen)} projects.")


def main() -> None:
    if os.path.exists(DB_PATH):
        os.remove(DB_PATH)

    conn = sqlite3.connect(DB_PATH)
    try:
        init_db(conn)
        load_csv(conn, CSV_PATH)

        counts = {
            tbl: conn.execute(f"SELECT COUNT(*) FROM {tbl}").fetchone()[0]
            for tbl in ("projects", "subjects", "samples", "cell_counts")
        }
        for tbl, n in counts.items():
            print(f"  {tbl}: {n} rows")
        print(f"Database written to {DB_PATH}")
    finally:
        conn.close()


if __name__ == "__main__":
    main()
