from contextlib import closing
import os
import sqlite3
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from build_sqlite import build


class SQLiteSnapshotTests(unittest.TestCase):
    def test_build_creates_queryable_evidence_database(self):
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "family_history_kb.sqlite"
            self.assertEqual(build(output=output), (21, 42, 45, 2))
            with closing(sqlite3.connect(output)) as connection:
                self.assertEqual(connection.execute("PRAGMA integrity_check").fetchone()[0], "ok")
                self.assertEqual(connection.execute("SELECT value FROM metadata WHERE key='release'").fetchone()[0], "FHKB-2026-10-14.5")
                self.assertEqual(connection.execute("SELECT COUNT(*) FROM conditions").fetchone()[0], 21)
                self.assertEqual(connection.execute("SELECT COUNT(*) FROM gene_links").fetchone()[0], 42)
                self.assertEqual(connection.execute("SELECT COUNT(*) FROM variant_assertions").fetchone()[0], 45)
                self.assertEqual(connection.execute("SELECT COUNT(*) FROM genotype_rules").fetchone()[0], 2)
                self.assertEqual(connection.execute("SELECT COUNT(*) FROM pending_evidence").fetchone()[0], 3)
                self.assertEqual(connection.execute(
                    "SELECT gene FROM pending_evidence WHERE auto_match=0 ORDER BY gene"
                ).fetchall(), [("ALG5",), ("ALG9",), ("EPCAM",)])
                source = connection.execute(
                    "SELECT source_url FROM variant_assertions WHERE condition_id=? AND normalized_variant_id=?",
                    ("HBOC", "NC_000017.11:g.43106487A>C"),
                ).fetchone()[0]
                self.assertEqual(source, "https://www.ncbi.nlm.nih.gov/clinvar/RCV000047597/")
                self.assertEqual(connection.execute(
                    "SELECT phase FROM genotype_rules WHERE id='SERPINA1_PI_SZ'"
                ).fetchone()[0], "trans_verified")

    def test_builder_replaces_existing_snapshot_atomically(self):
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "family_history_kb.sqlite"
            build(output=output)
            first = output.read_bytes()
            build(output=output)
            self.assertEqual(output.read_bytes(), first)

    def test_builder_closes_connection_before_replacing_snapshot(self):
        original_connect = sqlite3.connect
        original_replace = os.replace
        connections = []

        def track_connection(*args, **kwargs):
            connection = original_connect(*args, **kwargs)
            connections.append(connection)
            return connection

        def replace_after_close(source, target):
            self.assertEqual(len(connections), 1)
            with self.assertRaises(sqlite3.ProgrammingError):
                connections[0].execute("SELECT 1")
            original_replace(source, target)

        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "family_history_kb.sqlite"
            with patch("build_sqlite.sqlite3.connect", side_effect=track_connection), patch(
                "build_sqlite.os.replace", side_effect=replace_after_close
            ):
                self.assertEqual(build(output=output), (21, 42, 45, 2))
            self.assertTrue(output.is_file())

    def test_builder_preserves_snapshot_and_cleans_temporary_file_on_failure(self):
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "family_history_kb.sqlite"
            output.write_bytes(b"previous snapshot")
            with patch("build_sqlite.SCHEMA", "CREATE TABLE broken ("):
                with self.assertRaises(sqlite3.OperationalError):
                    build(output=output)
            self.assertEqual(output.read_bytes(), b"previous snapshot")
            self.assertEqual(list(Path(directory).glob(".fhkb-*.sqlite")), [])


if __name__ == "__main__":
    unittest.main()
