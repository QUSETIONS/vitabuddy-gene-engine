#!/usr/bin/env python3
"""Build an indexed, read-only-consumer SQLite snapshot from curated JSONL."""
from __future__ import annotations

import argparse
from contextlib import closing
import json
import os
from pathlib import Path
import sqlite3
import tempfile

from family_history_kb import ROOT, load


SCHEMA = """
PRAGMA foreign_keys=ON;
CREATE TABLE metadata (key TEXT PRIMARY KEY, value TEXT NOT NULL);
CREATE TABLE conditions (
    id TEXT PRIMARY KEY, name_cn TEXT NOT NULL, kind TEXT NOT NULL,
    report_template TEXT NOT NULL, description TEXT NOT NULL,
    source_url TEXT NOT NULL, reviewed_on TEXT NOT NULL
);
CREATE TABLE gene_links (
    condition_id TEXT NOT NULL REFERENCES conditions(id), gene TEXT NOT NULL,
    inheritance TEXT NOT NULL, mechanism TEXT NOT NULL,
    source_url TEXT NOT NULL, reviewed_on TEXT NOT NULL,
    PRIMARY KEY (condition_id, gene)
);
CREATE TABLE variant_assertions (
    condition_id TEXT NOT NULL, gene TEXT NOT NULL, genome_build TEXT NOT NULL,
    normalized_variant_id TEXT NOT NULL, mechanism TEXT NOT NULL,
    classification TEXT NOT NULL, review_status_stars INTEGER,
    effect TEXT, required_allele_count INTEGER, allele_orientation TEXT,
    source_url TEXT NOT NULL, reviewed_on TEXT NOT NULL,
    PRIMARY KEY (condition_id, gene, genome_build, normalized_variant_id),
    FOREIGN KEY (condition_id, gene) REFERENCES gene_links(condition_id, gene)
);
CREATE TABLE genotype_rules (
    id TEXT PRIMARY KEY, condition_id TEXT NOT NULL, gene TEXT NOT NULL,
    genome_build TEXT NOT NULL, genotype TEXT NOT NULL,
    requirements_json TEXT NOT NULL, phase TEXT NOT NULL, effect TEXT NOT NULL,
    source_url TEXT NOT NULL, reviewed_on TEXT NOT NULL,
    FOREIGN KEY (condition_id, gene) REFERENCES gene_links(condition_id, gene)
);
CREATE TABLE pending_evidence (
    condition_id TEXT NOT NULL, gene TEXT NOT NULL,
    status TEXT NOT NULL, auto_match INTEGER NOT NULL CHECK(auto_match=0),
    reason_cn TEXT NOT NULL, required_input_cn TEXT NOT NULL,
    candidate_json TEXT, source_url TEXT NOT NULL, reviewed_on TEXT NOT NULL,
    PRIMARY KEY (condition_id, gene),
    FOREIGN KEY (condition_id, gene) REFERENCES gene_links(condition_id, gene)
);
CREATE INDEX idx_gene_links_gene ON gene_links(gene);
CREATE INDEX idx_assertions_variant ON variant_assertions(genome_build, normalized_variant_id);
CREATE INDEX idx_assertions_gene ON variant_assertions(gene);
CREATE INDEX idx_genotype_rules_condition ON genotype_rules(condition_id);
CREATE INDEX idx_pending_evidence_status ON pending_evidence(status);
"""


def build(root: Path = ROOT, output: Path | None = None) -> tuple[int, int, int, int]:
    kb = load(root)
    target = (output or root / "family_history_kb.sqlite").resolve()
    target.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary_name = tempfile.mkstemp(prefix=".fhkb-", suffix=".sqlite", dir=target.parent)
    os.close(descriptor)
    temporary = Path(temporary_name)
    try:
        with closing(sqlite3.connect(temporary)) as connection, connection:
            connection.executescript(SCHEMA)
            connection.executemany("INSERT INTO metadata VALUES (?, ?)", [
                ("release", kb["manifest"]["release"]),
                ("schema_version", kb["manifest"]["schema_version"]),
                ("reviewed_on", kb["manifest"]["reviewed_on"]),
            ])
            connection.executemany("INSERT INTO conditions VALUES (?, ?, ?, ?, ?, ?, ?)", [
                tuple(row[key] for key in ("id", "name_cn", "kind", "report_template", "description", "source_url", "reviewed_on"))
                for row in kb["conditions"]
            ])
            connection.executemany("INSERT INTO gene_links VALUES (?, ?, ?, ?, ?, ?)", [
                tuple(row[key] for key in ("condition_id", "gene", "inheritance", "mechanism", "source_url", "reviewed_on"))
                for row in kb["links"]
            ])
            connection.executemany("INSERT INTO variant_assertions VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)", [
                (row["condition_id"], row["gene"], row["genome_build"], row["normalized_variant_id"],
                 row["mechanism"], row["classification"], row.get("review_status_stars"),
                 row.get("effect"), row.get("required_allele_count"), row.get("allele_orientation"),
                 row["source_url"], row["reviewed_on"])
                for row in kb["assertions"]
            ])
            connection.executemany("INSERT INTO genotype_rules VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)", [
                (row["id"], row["condition_id"], row["gene"], row["genome_build"], row["genotype"],
                 json.dumps(row["requirements"], ensure_ascii=False, separators=(",", ":")),
                 row["phase"], row["effect"], row["source_url"], row["reviewed_on"])
                for row in kb["genotype_rules"]
            ])
            connection.executemany("INSERT INTO pending_evidence VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)", [
                (row["condition_id"], row["gene"], row["status"], 0,
                 row["reason_cn"], row["required_input_cn"],
                 json.dumps(row["candidate"], ensure_ascii=False, separators=(",", ":")) if row.get("candidate") else None,
                 row["source_url"], row["reviewed_on"])
                for row in kb["pending_evidence"]
            ])
            if connection.execute("PRAGMA integrity_check").fetchone()[0] != "ok":
                raise ValueError("SQLite integrity check failed")
        os.replace(temporary, target)
    finally:
        temporary.unlink(missing_ok=True)
    return len(kb["conditions"]), len(kb["links"]), len(kb["assertions"]), len(kb["genotype_rules"])


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    conditions, links, assertions, genotypes = build(args.root, args.output)
    print(f"BUILD=PASS conditions={conditions} gene_links={links} variant_assertions={assertions} genotype_rules={genotypes}")


if __name__ == "__main__":
    main()
