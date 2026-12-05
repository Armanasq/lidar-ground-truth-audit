import fcntl
import hashlib
import json
import os
from pathlib import Path
from typing import IO, Any


def file_identity(path: Path) -> dict[str, Any]:
    path = Path(path)
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        before = os.fstat(stream.fileno())
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            digest.update(block)
        after = os.fstat(stream.fileno())
        current = path.stat()
    if (before.st_dev, before.st_ino, before.st_size, before.st_mtime_ns) != (
        after.st_dev, after.st_ino, after.st_size, after.st_mtime_ns
    ):
        raise ValueError(f'Input changed while hashing: {path.name}')
    if (after.st_dev, after.st_ino) != (current.st_dev, current.st_ino):
        raise ValueError(f'Input replaced while hashing: {path.name}')
    return {'name': path.name, 'bytes': after.st_size, 'sha256': digest.hexdigest()}


def fingerprint(record: dict[str, Any]) -> str:
    data = json.dumps(record, sort_keys=True, separators=(',', ':'), allow_nan=False).encode('utf-8')
    return hashlib.sha256(data).hexdigest()


def lock_output(output: Path) -> IO[str]:
    stream = output.with_suffix('.lock').open('a', encoding='utf-8')
    try:
        fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError as exc:
        stream.close()
        raise RuntimeError(f'Another audit owns {output.name}') from exc
    except OSError:
        stream.close()
        raise
    return stream


def bind_output(output: Path, contract: dict[str, Any]) -> Path:
    manifest = output.with_suffix('.manifest.json')
    record = {'schema_version': 1, 'fingerprint': fingerprint(contract), 'contract': contract}
    if manifest.exists():
        saved = json.loads(manifest.read_text(encoding='utf-8'))
        if saved != record:
            raise ValueError(f'Run configuration differs from {manifest.name}; use a fresh worktree')
        return manifest
    if output.exists() and output.stat().st_size:
        raise ValueError(f'Cannot resume unversioned results: {output.name}; preserve them and use a fresh worktree')
    with manifest.open('x', encoding='utf-8') as stream:
        json.dump(record, stream, sort_keys=True, indent=2, allow_nan=False)
        stream.write('\n')
    return manifest


def completed_names(output: Path) -> set[str]:
    if not output.exists():
        return set()
    names = set()
    with output.open(encoding='utf-8') as stream:
        for number, line in enumerate(stream, 1):
            if not line.endswith('\n'):
                raise ValueError(f'Unterminated scan record at {output.name}:{number}')
            record = json.loads(line)
            name = record.get('name') if isinstance(record, dict) else None
            if not isinstance(name, str) or not name or name in names:
                raise ValueError(f'Invalid or duplicated scan at {output.name}:{number}')
            names.add(name)
    return names
