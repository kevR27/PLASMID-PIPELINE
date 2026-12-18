"""Record each assembler outcome, retaining failed attempts and existing outputs."""
import argparse
import csv
from datetime import datetime, timezone
import json
from pathlib import Path
import shutil
import uuid

from Bio import SeqIO
from bounded_process import AssemblyFailure, bounded_run
from run_nanoplasty import run as run_nanoplasty


def stamp():
    return datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ') + '_' + uuid.uuid4().hex[:8]


def write_json(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix('.json.tmp')
    temporary.write_text(json.dumps(data, indent=2) + '\n')
    temporary.replace(path)


def fasta_lengths(path):
    if not path.is_file():
        raise AssemblyFailure(f'Missing assembly: {path}')
    records = list(SeqIO.parse(path, 'fasta'))
    if not records or any(not r.seq or set(str(r.seq).upper()) - set('ACGTN') for r in records):
        raise AssemblyFailure(f'Empty or invalid assembly: {path}')
    return [len(r.seq) for r in records]


def validate_np(raw, report, expected, sample):
    lengths = fasta_lengths(raw)
    if len(lengths) != 1 or not .7 * expected <= lengths[0] <= 1.3 * expected or not report.is_file():
        raise AssemblyFailure('NANOPlasty lacks a validated near-length contig/source report')
    with report.open() as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    if (len(rows) != 1 or rows[0].get('sample') != sample
            or rows[0].get('length_bp') != str(lengths[0])
            or rows[0].get('expected_length_bp') != str(expected)):
        raise AssemblyFailure('Invalid NANOPlasty source report')
    source = Path(rows[0]['source_fasta'])
    source_records = list(SeqIO.parse(source, 'fasta')) if source.is_file() else []
    if len(source_records) != 1 or str(source_records[0].seq).upper() != str(next(SeqIO.parse(raw, 'fasta')).seq).upper():
        raise AssemblyFailure('NANOPlasty native source does not match the selected FASTA')
    return lengths


def validate_flye(folder):
    lengths = fasta_lengths(folder / 'assembly.fasta')
    graph = folder / 'assembly_graph.gfa'
    if not graph.is_file() or not graph.stat().st_size:
        raise AssemblyFailure('Flye assembly graph is missing or empty')
    return lengths


def run_flye(a, root):
    attempts = root / 'attempts'
    attempt = attempts / ('run_' + stamp())
    attempt.mkdir(parents=True)
    raw = attempt / 'assembly_raw'
    status = attempt / 'status.txt'
    status.write_text('RUNNING\n')
    cmd = ['flye', '--nano-hq', str(Path(a.reads).resolve()), '--out-dir', str(raw.resolve()),
           '--threads', str(a.threads)]
    if a.coverage > 0:
        cmd += ['--genome-size', str(a.expected), '--asm-coverage', str(a.coverage)]
    try:
        bounded_run(cmd, attempt / 'flye_stdout.log', a.timeout, mirror=True)
        validate_flye(raw)
        # Materialize final-file symlinks before moving the successful directory.
        for file in raw.iterdir():
            if file.is_symlink() and file.is_file():
                temporary = file.with_name(file.name + '.copy')
                shutil.copy2(file, temporary)
                temporary.replace(file)
        current = root / 'assembly_raw'
        if current.is_symlink():
            raise ValueError(f'Refusing symlinked Flye directory: {current}')
        previous = None
        if current.exists():
            previous = attempts / ('previous_raw_' + stamp())
            current.rename(previous)
        try:
            raw.rename(current)
        except Exception:
            if previous is not None:
                previous.rename(current)
            raise
        status.write_text('SUCCESS\n')
    except KeyboardInterrupt:
        status.write_text('INTERRUPTED\n')
        raise
    except Exception as exc:
        status.write_text(f'FAILED\n{exc}\n')
        raise


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--assembler', choices=['nanoplasty', 'flye'], required=True)
    for name in ('sample', 'reads', 'design', 'status'):
        p.add_argument('--' + name, required=True)
    p.add_argument('--expected', required=True, type=int)
    p.add_argument('--timeout', type=int, default=3600)
    p.add_argument('--max-empty-queries', type=int, default=100)
    p.add_argument('--threads', type=int, default=4)
    p.add_argument('--coverage', type=int, default=100)
    p.add_argument('--script')
    p.add_argument('--seed')
    p.add_argument('--config-file')
    p.add_argument('--reuse', choices=['yes', 'no'], default='no')
    a = p.parse_args()
    root = Path(a.status).parent
    root.mkdir(parents=True, exist_ok=True)
    if a.assembler == 'nanoplasty':
        if not a.script or not a.config_file or not a.seed:
            p.error('NANOPlasty needs --script, --config-file, and --seed')
        raw = root / f'assembly_raw_{a.sample}.fasta'
        report = root / 'assembly_source.tsv'
        validate = lambda: validate_np(raw, report, a.expected, a.sample)
        existing = [raw, report]
    else:
        raw = root / 'assembly_raw' / 'assembly.fasta'
        validate = lambda: validate_flye(raw.parent)
        existing = [raw, raw.parent / 'assembly_graph.gfa', raw.parent / 'flye.log']
    result = dict(assembler=a.assembler, status='FAILED', message='', raw_fasta=None,
                  raw_lengths_bp=[], reused=False)
    try:
        # Explicit opt-in for migration/resume of the same input run only.
        inputs = [Path(a.reads), Path(a.design)] + ([Path(a.seed)] if a.seed else [])
        if a.reuse == 'yes' and all(f.is_file() for f in existing):
            try:
                if min(f.stat().st_mtime for f in existing) >= max(f.stat().st_mtime for f in inputs):
                    lengths = validate()
                    if a.assembler == 'flye' and 'Final assembly:' not in existing[-1].read_text(errors='replace'):
                        raise AssemblyFailure('Legacy Flye log lacks successful finalization')
                    result['reused'] = True
            except AssemblyFailure as exc:
                print(f'Existing assembly not reusable: {exc}', flush=True)
        if not result['reused']:
            if a.assembler == 'nanoplasty':
                a.native_folder = str(root / 'native')
                a.output_fasta, a.source_report = str(raw), str(report)
                a.design_length, a.timeout_seconds = a.expected, a.timeout
                run_nanoplasty(a)
            else:
                run_flye(a, root)
            lengths = validate()
        result.update(status='SUCCESS', raw_fasta=str(raw), raw_lengths_bp=lengths,
                      message='Validated existing assembly' if result['reused'] else 'Assembly completed')
    except AssemblyFailure as exc:
        result['message'] = str(exc)
    write_json(a.status, result)
    print(json.dumps(result), flush=True)


if __name__ == '__main__':
    main()
