"""Regression tests for the result-only cleanup (no real sequence data)."""
import json
from pathlib import Path
import tempfile
import unittest
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from cleanup_sample import cleanup, cleanup_completed


class CleanupTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.sample = self.root / "results" / "sample"
        self.state = {"sample": "sample", "assembly_status": "BOTH_ASSEMBLIES",
                      "nanoplasty": {"status": "SUCCESS"}, "flye": {"status": "SUCCESS"}}

    def file(self, name, content="example"):
        path = self.sample / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(content)
        return path

    def populate(self):
        source = self.file("nanoplasty/native/Assembly_final_sample.fasta", ">a\nACGT\n")
        report = "sample\tsource_fasta\texpected_length_bp\nsample\t" + str(source) + "\t4\n"
        self.file("nanoplasty/assembly_source.tsv", report)
        self.file("nanoplasty/assembly_raw_sample.fasta", ">a\nACGT\n")
        self.file("nanoplasty/native/Assembly_sample_option_2.fa", ">b\nACGA\n")
        self.file("nanoplasty/native/Log_NP_sample.txt", "log")
        for folder in ("TMP", "tmp", "BLAST_DB_NP", "unclassified"):
            self.file(f"nanoplasty/native/{folder}/assembly_read.seq")
        self.file("nanoplasty/native/dump.doc")
        self.file("nanoplasty/native/reads.fasta")
        self.file("nanoplasty/attempts/run_old/native/TMP/query.seq")
        self.file("nanoplasty/attempts/run_old/status.txt", "FAILED")
        self.file("nanoplasty/attempts/run_old/nanoplasty_stdout.log")
        self.file("nanoplasty/attempts/previous_native_old/BLAST_DB_NP/db")
        self.file("nanoplasty/attempts/previous_native_old/Assembly_final_previous.fa")
        stage = self.file("flye/assembly_raw/00-assembly/assembly.fasta", ">a\nACGT\n")
        (stage.parent.parent / "assembly.fasta").symlink_to(stage)
        self.file("flye/assembly_raw/assembly_graph.gfa")
        self.file("flye/assembly_raw/flye.log")
        self.file("flye/assembly_raw/random-stage/large.seq")
        self.file("flye/attempts/run_old/assembly_raw/00-assembly/temp")
        self.file("flye/attempts/run_old/status.txt", "FAILED")
        self.file("alignments/reads_to_design.bam")
        self.file("assembly/assembly_oriented.fasta")
        self.file("previous_validation/run-old/assembly/assembly_oriented.fasta")
        self.file("assembly/selection.json", json.dumps(self.state))
        self.file("analysis.done", json.dumps({"assembly_status": "BOTH_ASSEMBLIES"}))

    def test_nanoplasty_tmp_sequences_directories(self):
        self.populate()
        payloads = ("nanoplasty/native",
                    "nanoplasty/attempts/run_old/native",
                    "nanoplasty/attempts/previous_native_old")
        folders = ("TMP_SEQUENCES_NP", "tmp_sequences_np",
                   "TMP_other", "BLAST_DB_NP", "blast_db_other")
        for payload in payloads:
            for folder in folders:
                # A misleading assembly filename must not protect a temporary directory.
                self.file(f"{payload}/{folder}/Assembly_final_example.fasta", ">a\\nACGT\\n")
                self.file(f"{payload}/{folder}/query.seq")
                self.file(f"{payload}/{folder}/dump.doc")
        removed, skipped = cleanup(self.sample, self.state, True)
        self.assertTrue(removed)
        self.assertFalse(skipped)
        for payload in payloads:
            for folder in folders:
                self.assertFalse((self.sample / payload / folder).exists())
        self.assertTrue((self.sample / "nanoplasty/native/Assembly_final_sample.fasta").is_file())
        self.assertTrue((self.sample / "nanoplasty/assembly_source.tsv").is_file())

    def test_compact_current_and_old(self):
        self.populate()
        sentinel = self.root / "original.fastq"
        sentinel.write_text("original")
        (self.sample / "nanoplasty/native/unused_link.seq").symlink_to(sentinel)
        removed, skipped = cleanup(self.sample, self.state, True)
        self.assertTrue(removed)
        self.assertFalse(skipped)
        for folder in ("TMP", "tmp", "BLAST_DB_NP", "unclassified", "dump.doc", "reads.fasta"):
            self.assertFalse((self.sample / "nanoplasty/native" / folder).exists())
        self.assertFalse((self.sample / "nanoplasty/attempts/run_old/native").exists())
        self.assertFalse((self.sample / "flye/attempts/run_old/assembly_raw").exists())
        for path in ("nanoplasty/native/Assembly_final_sample.fasta",
                     "nanoplasty/native/Assembly_sample_option_2.fa",
                     "nanoplasty/native/Log_NP_sample.txt",
                     "nanoplasty/assembly_raw_sample.fasta",
                     "nanoplasty/assembly_source.tsv",
                     "nanoplasty/attempts/run_old/status.txt",
                     "nanoplasty/attempts/run_old/nanoplasty_stdout.log",
                     "nanoplasty/attempts/previous_native_old/Assembly_final_previous.fa",
                     "flye/assembly_raw/assembly.fasta", "flye/assembly_raw/assembly_graph.gfa",
                     "flye/assembly_raw/flye.log", "alignments/reads_to_design.bam",
                     "assembly/assembly_oriented.fasta",
                     "previous_validation/run-old/assembly/assembly_oriented.fasta"):
            self.assertTrue((self.sample / path).is_file(), path)
        self.assertFalse((self.sample / "flye/assembly_raw/assembly.fasta").is_symlink())
        self.assertEqual((self.sample / "flye/assembly_raw/assembly.fasta").read_text(), ">a\nACGT\n")
        self.assertEqual(sentinel.read_text(), "original")
        self.assertEqual(cleanup(self.sample, self.state, True), ([], []))

    def test_failed_or_unresolved_payload_cleaned(self):
        self.state.update(assembly_status="FAILED")
        self.state["nanoplasty"]["status"] = "FAILED"
        self.state["flye"]["status"] = "FAILED"
        self.file("nanoplasty/native/TMP/large.seq")
        self.file("flye/assembly_raw/00-assembly/large.seq")
        self.file("flye/assembly_raw/flye.log")
        cleanup(self.sample, self.state, True)
        self.assertFalse((self.sample / "nanoplasty/native").exists())
        self.assertFalse((self.sample / "flye/assembly_raw/00-assembly").exists())
        self.assertTrue((self.sample / "flye/assembly_raw/flye.log").exists())

    def test_missing_source_preserves_native(self):
        self.populate()
        (self.sample / "nanoplasty/native/Assembly_final_sample.fasta").unlink()
        _, skipped = cleanup(self.sample, self.state, True)
        self.assertTrue(skipped)
        self.assertTrue((self.sample / "nanoplasty/native/TMP").exists())

    def test_preview_and_off(self):
        self.populate()
        self.assertEqual(cleanup(self.sample, self.state, False), ([], []))
        planned, skipped = cleanup(self.sample, self.state, True, preview=True)
        self.assertTrue(planned)
        self.assertFalse(skipped)
        self.assertTrue((self.sample / "nanoplasty/native/TMP").exists())
        self.assertTrue((self.sample / "flye/assembly_raw/assembly.fasta").is_symlink())

    def test_batch_does_not_clean_incomplete(self):
        self.populate()
        incomplete = self.sample.parent / "incomplete" / "nanoplasty/native/TMP"
        incomplete.mkdir(parents=True)
        (incomplete / "temp.seq").write_text("temp")
        cleanup_completed(self.sample.parent, apply=False)
        self.assertTrue((self.sample / "nanoplasty/native/TMP").exists())
        cleanup_completed(self.sample.parent, apply=True)
        self.assertFalse((self.sample / "nanoplasty/native/TMP").exists())
        self.assertTrue((incomplete / "temp.seq").exists())
        report = json.loads((self.sample / "analysis.done").read_text())
        self.assertEqual(report["cleanup_mode"], "results_only")

    def test_new_attempt_is_not_deleted(self):
        self.populate()
        attempt = self.file("nanoplasty/attempt_status.json", "{}")
        # Make timestamp change explicit on filesystems with coarse timestamps.
        import os
        timestamp = (self.sample / "analysis.done").stat().st_mtime + 10
        os.utime(attempt, (timestamp, timestamp))
        cleanup_completed(self.sample.parent, apply=True)
        self.assertTrue((self.sample / "nanoplasty/native/TMP").exists())


if __name__ == "__main__":
    unittest.main()
