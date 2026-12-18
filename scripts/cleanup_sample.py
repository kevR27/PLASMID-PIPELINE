"""Clean successful native assembler intermediates after a sample is complete."""
import argparse
import json
import os
from pathlib import Path


def cleanup(sample_dir, selection, enabled):
    import shutil
    import tempfile

    removed = []
    skipped = []
    flye_stages = ("00-assembly", "10-consensus", "20-repeat",
                   "30-contigger", "40-polishing")
    # Only known temporary files and nucleotide BLAST database components.
    # Keep all native FASTAs, alternative assemblies, configs and logs.
    np_temp_suffixes = {
        ".tmp", ".temp", ".nhr", ".nin", ".nsq", ".ndb", ".not",
        ".ntf", ".nto", ".nal", ".njs", ".nog", ".nos", ".nsi", ".nsd",
    }

    def safe_path(path):
        # Never follow symlinked directories or delete symlinked files.
        return not any(p.is_symlink() for p in (path, *path.parents))

    def remove_file(path):
        if safe_path(path) and path.is_file():
            path.unlink()
            removed.append(str(path))

    def clean_flye(folder):
        if not safe_path(folder) or not folder.is_dir():
            return
        required = [folder / "assembly.fasta", folder / "assembly_graph.gfa"]
        if not all(p.is_file() and p.stat().st_size > 0 for p in required):
            skipped.append(f"{folder}: missing final assembly or graph")
            return

        stages = [folder / name for name in flye_stages
                  if (folder / name).is_dir() and safe_path(folder / name)]
        if not stages:
            return

        # Final Flye files can be links into a stage directory. Copy the
        # linked data before deletion, preserving file contents and mtime.
        # If a retained directory/dangling link refers into a stage, keep
        # that stage instead of risking broken outputs.
        protected = set()
        stage_paths = {stage: stage.resolve() for stage in stages}
        for root, dirs, names in os.walk(folder, followlinks=False):
            root = Path(root)
            if root == folder:
                dirs[:] = [name for name in dirs if name not in flye_stages]
            for name in dirs + names:
                link = root / name
                if not link.is_symlink():
                    continue
                target = link.resolve()
                affected = {stage for stage, real in stage_paths.items()
                            if target == real or real in target.parents}
                if not affected:
                    continue
                if not link.is_file():
                    protected.update(affected)
                    continue
                # Atomic replacement of the link with an independent file.
                fd, tmp_name = tempfile.mkstemp(prefix=".cleanup_", dir=link.parent)
                os.close(fd)
                tmp = Path(tmp_name)
                try:
                    shutil.copy2(target, tmp)
                    os.replace(tmp, link)
                finally:
                    if tmp.exists():
                        tmp.unlink()

        for stage in stages:
            if stage in protected:
                skipped.append(f"{stage}: retained output links into this stage")
                continue
            shutil.rmtree(stage)
            removed.append(str(stage))

    if enabled and safe_path(sample_dir) and sample_dir.is_dir():
        if selection["flye"]["status"] == "SUCCESS" and selection["flye_normalization"] not in ("UNRESOLVED", "NOT_ASSESSED"):
            clean_flye(sample_dir / "flye" / "assembly_raw")
        if selection["nanoplasty"]["status"] == "SUCCESS":
            native = sample_dir / "nanoplasty" / "native"
            if safe_path(native) and native.is_dir():
                for path in native.rglob("*"):
                    if path.suffix.lower() in np_temp_suffixes:
                        remove_file(path)
        # Keep failed attempts intact; only successful workflow intermediates.
        alignments = sample_dir / "alignments"
        for path in alignments.glob("reads_to_*.bam.tmp.*.bam"):
            remove_file(path)
        remove_file(sample_dir / "assembly_vs_design" / "differences.vcf.unnormalized")
    return removed, skipped


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--selection", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--enabled", choices=["yes", "no"], required=True)
    a = p.parse_args()
    state = json.loads(Path(a.selection).read_text())
    output = Path(a.output)
    removed, skipped = cleanup(output.parent, state, a.enabled == "yes")
    output.write_text(json.dumps(dict(assembly_status=state["assembly_status"],
        cleanup_enabled=a.enabled == "yes", removed=removed, skipped=skipped), indent=2) + "\n")


if __name__ == "__main__":
    main()
