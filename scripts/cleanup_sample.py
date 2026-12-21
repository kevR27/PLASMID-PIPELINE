"""Compact assembler-owned directories after sample analysis has completed.

Keep observed assembly evidence and logs, not the assembler's working files.
Run the batch mode only while the workflow is stopped.
"""
import argparse
import csv
import json
import os
from pathlib import Path
import shutil
import tempfile


# Flye's final output files may be symlinks to its intermediate stages.
FLYE_RESULTS = {
    "assembly.fasta", "assembly_graph.gfa", "assembly_graph.gv",
    "assembly_info.txt", "flye.log", "params.json",
}
# Case-insensitive temporary directory markers, including TMP_SEQUENCES_NP,
# tmp*, TMP*, BLAST_DB_NP and blast_db*. Never retain candidates inside them.
NP_TEMP_DIRECTORY_MARKERS = ("tmp", "temp", "blast", "database")

NP_EXCLUDE = ("assembled_read", "reads", "read_", "tmp", "seed", "query",
              "reference", "quality", "blast_db", "database", "partial")


def safe_path(path):
    return not any(p.is_symlink() for p in (path, *path.parents))


def np_log(name):
    name = name.lower()
    return (name.endswith(".log") or
            (name.startswith(("log", "config", "nanoplasty_config")) and
             name.endswith((".txt", ".tsv", ".cfg", ".ini"))) or
            name == "status.txt")


def np_candidate(path, max_size):
    """Keep small, assembly-named FASTAs as evidence, not read collections."""
    name = path.name.lower()
    return (path.suffix.lower() in (".fa", ".fna", ".fasta")
            and any(word in name for word in ("assembly", "contig", "circular"))
            and not any(word in name for word in NP_EXCLUDE)
            and path.is_file() and path.stat().st_size <= max_size)


def np_keep(folder, source=None, max_size=1_000_000):
    keep = set()
    for root, dirs, names in os.walk(folder, followlinks=False):
        root = Path(root)
        # Native query/BLAST and temporary directories never contain candidates
        # accepted by the NANOPlasty output adapter.
        dirs[:] = [name for name in dirs if
                   not any(word in name.lower() for word in NP_TEMP_DIRECTORY_MARKERS)
                   and not (root / name).is_symlink()]
        for name in names:
            path = root / name
            if (root == folder and np_log(name) and path.is_file()) or np_candidate(path, max_size):
                keep.add(path)
    if source is not None:
        keep.add(source)
    return keep


def selected_native_source(sample_dir, selection, skipped):
    """Protect the exact file referenced by assembly_source.tsv for reuse."""
    root = sample_dir / "nanoplasty" / "native"
    report = sample_dir / "nanoplasty" / "assembly_source.tsv"
    if not report.is_file():
        if selection["nanoplasty"]["status"] == "SUCCESS":
            skipped.append(f"{root}: successful NANOPlasty source report missing")
            return False, None, 1_000_000
        return True, None, 1_000_000
    if not safe_path(report):
        skipped.append(f"{root}: source report is symlinked")
        return False, None, 1_000_000
    try:
        with report.open(newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        if len(rows) != 1:
            raise ValueError("expected one source record")
        row = rows[0]
        if row.get("sample") != sample_dir.name:
            raise ValueError("source belongs to a different sample")
        source = Path(os.path.abspath(row["source_fasta"]))
        root_absolute = Path(os.path.abspath(root))
        relative = source.relative_to(root_absolute)
        source = root / relative
        if not source.is_file() or source.stat().st_size == 0:
            raise ValueError("native source FASTA missing or empty")
        max_size = max(1_000_000, 12 * int(row["expected_length_bp"]))
    except (OSError, ValueError, KeyError) as exc:
        # Never destroy the native evidence if provenance cannot be checked.
        skipped.append(f"{root}: cannot protect native source ({exc})")
        return False, None, 1_000_000
    return True, source, max_size


def compact(folder, keep, removed, skipped, preview):
    """Delete everything except retained files and their parent directories.

    Never follow symlinked directories; materialize kept internal file links
    before deleting their targets. A doubtful retained link protects the
    entire payload instead of risking a damaged assembly.
    """
    if not folder.exists() and not folder.is_symlink():
        return
    if not safe_path(folder) or not folder.is_dir():
        skipped.append(f"{folder}: unsafe or symlinked payload")
        return
    real = folder.resolve()
    for path in sorted(keep):
        if not path.is_relative_to(folder) or not safe_path(path.parent):
            skipped.append(f"{folder}: unsafe retained path {path}")
            return
        if not path.is_file():
            skipped.append(f"{folder}: retained file invalid or missing: {path}")
            return
        if path.is_symlink():
            target = path.resolve()
            if not target.is_relative_to(real):
                skipped.append(f"{folder}: retained link points outside payload: {path}")
                return

    if not preview:
        for path in sorted(keep):
            if path.is_symlink():
                fd, name = tempfile.mkstemp(prefix=".cleanup_", dir=path.parent)
                os.close(fd)
                tmp = Path(name)
                try:
                    shutil.copy2(path.resolve(), tmp)
                    os.replace(tmp, path)
                finally:
                    tmp.unlink(missing_ok=True)

    parents = {parent for path in keep for parent in path.parents
               if parent != folder and parent.is_relative_to(folder)}

    def prune(directory):
        for path in sorted(directory.iterdir()):
            if path in keep:
                continue
            if path in parents:
                prune(path)
                continue
            if not preview:
                if path.is_dir() and not path.is_symlink():
                    shutil.rmtree(path)
                else:
                    path.unlink()
            removed.append(str(path))

    prune(folder)
    # Keep the payload root if it contains retained results. Otherwise remove
    # even the empty native/assembly_raw folder.
    if not keep:
        if not preview:
            folder.rmdir()
        removed.append(str(folder))


def cleanup(sample_dir, selection, enabled, preview=False):
    removed, skipped = [], []
    if not enabled:
        return removed, skipped
    if not safe_path(sample_dir) or not sample_dir.is_dir():
        return removed, [f"{sample_dir}: unsafe sample directory"]

    def clean_np(folder, source=None, max_size=1_000_000):
        if folder.is_symlink():
            skipped.append(f"{folder}: symlinked payload")
        elif safe_path(folder) and folder.is_dir():
            compact(folder, np_keep(folder, source, max_size), removed, skipped, preview)

    def clean_flye(folder):
        if folder.is_symlink():
            skipped.append(f"{folder}: symlinked payload")
        elif safe_path(folder) and folder.is_dir():
            keep = {folder / name for name in FLYE_RESULTS
                    if (folder / name).is_file()}
            compact(folder, keep, removed, skipped, preview)

    # Current native source and candidate assemblies remain at their original
    # paths so validate_np and reuse_existing_assemblies still work.
    can_clean, source, max_size = selected_native_source(sample_dir, selection, skipped)
    np_root = sample_dir / "nanoplasty"
    if can_clean:
        clean_np(np_root / "native", source, max_size)

    flye_root = sample_dir / "flye"
    raw = flye_root / "assembly_raw"
    if selection["flye"]["status"] == "SUCCESS" and not all(
            (raw / name).is_file() and (raw / name).stat().st_size > 0
            for name in ("assembly.fasta", "assembly_graph.gfa")):
        skipped.append(f"{raw}: successful Flye output missing")
    else:
        clean_flye(raw)

    # Clean archived and failed payloads as well. Keep per-attempt status,
    # configuration, stdout logs, previous selected FASTAs and source reports.
    for root, archive_prefix, payload, cleaner in (
        (np_root, "previous_native_", "native", clean_np),
        (flye_root, "previous_raw_", "assembly_raw", clean_flye),
    ):
        if root == np_root and not can_clean:
            continue
        attempts = root / "attempts"
        if not safe_path(attempts) or not attempts.is_dir():
            continue
        for attempt in sorted(attempts.iterdir()):
            if not safe_path(attempt) or not attempt.is_dir():
                continue
            if attempt.name.startswith(archive_prefix):
                cleaner(attempt)
            elif attempt.name.startswith("run_"):
                cleaner(attempt / payload)

    def remove_file(path):
        if safe_path(path) and path.is_file():
            if not preview:
                path.unlink()
            removed.append(str(path))

    for path in (sample_dir / "alignments").glob("reads_to_*.bam.tmp.*.bam"):
        remove_file(path)
    remove_file(sample_dir / "assembly_vs_design" / "differences.vcf.unnormalized")
    return removed, skipped


def write_report(output, state, enabled, removed, skipped):
    report = dict(assembly_status=state["assembly_status"],
                  cleanup_enabled=enabled, cleanup_mode="results_only",
                  removed=removed, skipped=skipped)
    temporary = output.with_name(output.name + ".cleanup.tmp")
    temporary.write_text(json.dumps(report, indent=2) + "\n")
    temporary.replace(output)


def cleanup_completed(results, apply):
    """Manual migration for already completed samples, without running jobs."""
    if not safe_path(results) or not results.is_dir():
        raise ValueError(f"Unexpected results folder: {results}")
    for sample in sorted(results.iterdir()):
        done = sample / "analysis.done"
        selection = sample / "assembly" / "selection.json"
        if not safe_path(done) or not safe_path(selection):
            continue
        if not done.is_file() or not selection.is_file():
            continue
        # A newer selection or assembler attempt means this sample was
        # re-started after its old completion marker. Leave it untouched.
        if selection.stat().st_mtime_ns > done.stat().st_mtime_ns or any(
                p.is_file() and p.stat().st_mtime_ns > selection.stat().st_mtime_ns
                for p in (sample / "nanoplasty" / "attempt_status.json",
                          sample / "flye" / "attempt_status.json")):
            print(f"SKIPPED {sample}: newer assembly work")
            continue
        state = json.loads(selection.read_text())
        previous = json.loads(done.read_text())
        if state.get("sample") != sample.name or previous.get("assembly_status") != state.get("assembly_status"):
            print(f"SKIPPED {sample}: completion marker does not match selection")
            continue
        removed, skipped = cleanup(sample, state, True, preview=not apply)
        for path in removed:
            print(f"{'REMOVED' if apply else 'WOULD REMOVE'} {path}")
        for note in skipped:
            print(f"SKIPPED {note}")
        if apply:
            write_report(done, state, True, removed, skipped)
        print(f"{sample.name}: {len(removed)} files/directories "
              f"{'removed' if apply else 'to remove'}")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--selection")
    p.add_argument("--output")
    p.add_argument("--enabled", choices=["yes", "no"])
    p.add_argument("--results-folder", help="Preview cleanup for all completed samples")
    p.add_argument("--apply", action="store_true", help="Actually delete in batch mode")
    a = p.parse_args()
    if a.results_folder:
        if a.selection or a.output or a.enabled:
            p.error("Use --results-folder separately from workflow arguments")
        cleanup_completed(Path(a.results_folder), a.apply)
        return
    if not all((a.selection, a.output, a.enabled)) or a.apply:
        p.error("Workflow mode requires --selection, --output and --enabled")
    state = json.loads(Path(a.selection).read_text())
    output = Path(a.output)
    if state.get("sample") != output.parent.name:
        raise ValueError("Selection and output belong to different samples")
    removed, skipped = cleanup(output.parent, state, a.enabled == "yes")
    write_report(output, state, a.enabled == "yes", removed, skipped)


if __name__ == "__main__":
    main()
