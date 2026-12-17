"""Atomic, module-preserving updates to the single APTpy project JSON."""
import json
import os
import tempfile
import time
import fcntl
from contextlib import contextmanager
from pathlib import Path

@contextmanager
def project_lock(path):
    # OS file locks are released even when a module crashes or is force-quit.
    # A previous version's .write-lock directory can remain after a crash;
    # the separate .save-lock file lets the project recover without deleting it.
    lock = Path(str(path) + '.save-lock')
    deadline = time.monotonic() + 15
    with lock.open('a+b') as handle:
        while True:
            try:
                fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
                break
            except BlockingIOError:
                if time.monotonic() >= deadline:
                    raise TimeoutError('Another project save is in progress. Try again shortly.')
                time.sleep(.05)
        try:
            yield
        finally:
            fcntl.flock(handle, fcntl.LOCK_UN)

def merge_project(path, changes, *, require_new=False, check=None):
    path = Path(path).expanduser().resolve()
    if not isinstance(changes, dict):
        raise ValueError('Project update must be a JSON object.')
    with project_lock(path):
        if path.exists():
            if require_new:
                raise FileExistsError(f'Project already exists: {path}. Load it first.')
            current = json.loads(path.read_bytes())
            if not isinstance(current, dict):
                raise ValueError('The project must be a JSON object.')
        else:
            if not require_new:
                raise FileNotFoundError(f'Project does not exist: {path}')
            current = {}
        if check is not None:
            check(current)
        merged = {**current, **changes}
        raw = (json.dumps(merged, ensure_ascii=False, indent=2, allow_nan=False) + '\n').encode()
        fd, tmp = tempfile.mkstemp(prefix='.' + path.name + '.', suffix='.tmp', dir=path.parent)
        try:
            with os.fdopen(fd, 'wb') as output:
                output.write(raw)
                output.flush()
                os.fsync(output.fileno())
            if path.exists():
                os.chmod(tmp, path.stat().st_mode)
            os.replace(tmp, path)
        finally:
            if os.path.exists(tmp):
                os.unlink(tmp)
        return merged
