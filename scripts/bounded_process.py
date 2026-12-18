"""Run an assembler with a wall-clock limit, retaining its complete output."""
import os
import signal
import subprocess
import time


class AssemblyFailure(RuntimeError):
    """Expected assembly failure, not a workflow/infrastructure error."""


def bounded_run(command, log, timeout, max_empty_queries=0, mirror=False):
    if timeout <= 0 or max_empty_queries < 0:
        raise ValueError('Timeout must be positive and warning limit nonnegative')
    marker = b'Warning: [blastn] Query is Empty!'
    warnings, tail = 0, b''
    started = time.monotonic()
    with open(log, 'wb') as writer, open(log, 'rb') as reader:
        proc = subprocess.Popen(command, stdout=writer, stderr=subprocess.STDOUT,
                                start_new_session=True)
        def interrupt(signum, frame):
            raise KeyboardInterrupt(f'Interrupted by signal {signum}')
        previous = signal.signal(signal.SIGTERM, interrupt)
        try:
            while True:
                chunk = reader.read(1024 * 1024)
                if chunk:
                    data = tail + chunk
                    warnings += data.count(marker)
                    # Keep only an incomplete suffix of the marker, never a full match.
                    tail = next((data[-n:] for n in range(len(marker)-1, 0, -1)
                                 if data.endswith(marker[:n])), b'')
                    if mirror:
                        print(chunk.decode('utf-8', errors='replace'), end='', flush=True)
                if max_empty_queries and warnings >= max_empty_queries:
                    raise AssemblyFailure(f'Repeated empty BLAST queries ({warnings}); stopped at limit {max_empty_queries}')
                code = proc.poll()
                if code is not None and not chunk:
                    if code:
                        raise AssemblyFailure(f'Assembler exited with code {code}; see {log}')
                    return
                if time.monotonic() - started >= timeout:
                    raise AssemblyFailure(f'Assembler timed out after {timeout} seconds; see {log}')
                if not chunk:
                    time.sleep(.2)
        except BaseException:
            # Descendant BLAST processes must not survive the wrapper.
            try:
                os.killpg(proc.pid, signal.SIGTERM)
            except ProcessLookupError:
                pass
            try:
                proc.wait(timeout=5)
            except subprocess.TimeoutExpired:
                pass
            try:
                os.killpg(proc.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            proc.wait()
            raise
        finally:
            signal.signal(signal.SIGTERM, previous)
