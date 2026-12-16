"""Restore the two packaged SQLite snapshots and verify local data. Python 3.9+."""
import argparse
import hashlib
from pathlib import Path
import shutil
import sqlite3
import sys
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parents[1]
DATABASE = 'stability.sqlite'


def checksum(path):
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def verify(path, expected):
    if not path.is_file() or checksum(path) != expected:
        raise ValueError(f'Missing or modified file: {path}')


def verify_folder(folder, only_check):
    parts = (folder / 'SHA256SUMS').read_text(encoding='utf-8').splitlines()
    manifest = dict(line.split('  ', 1)[::-1] for line in parts)
    for name, digest in manifest.items():
        if name != DATABASE:
            verify(folder / name, digest)
    target = folder / DATABASE
    if DATABASE in manifest:
        if not target.exists() and not only_check:
            with tempfile.TemporaryDirectory(dir=folder) as temp:
                staged = Path(temp) / DATABASE
                with zipfile.ZipFile(folder / (DATABASE + '.zip')) as z:
                    if z.namelist() != [DATABASE]:
                        raise ValueError(f'Unexpected SQLite package in {folder}')
                    with z.open(DATABASE) as src, staged.open('xb') as dst:
                        shutil.copyfileobj(src, dst, 1024 * 1024)
                verify(staged, manifest[DATABASE])
                # Only create a new file. Never replace a locally edited database.
                if target.exists():
                    raise FileExistsError(target)
                staged.rename(target)
        verify(target, manifest[DATABASE])
        with sqlite3.connect(target.as_uri() + '?mode=ro', uri=True) as db:
            if db.execute('PRAGMA integrity_check').fetchall() != [('ok',)]:
                raise ValueError(f'Integrity check failed: {target}')
            if db.execute('PRAGMA foreign_key_check').fetchone():
                raise ValueError(f'Foreign key check failed: {target}')
            counts = tuple(db.execute(f'SELECT count(*) FROM {name}').fetchone()[0]
                           for name in ('Ligands', 'Constants', 'Evidence', 'Protonation'))
            expected = ((6736, 133496, 151627, 23847) if folder.name.endswith('_v2')
                        else (7168, 135171, 151627, 23847))
            if counts != expected:
                raise ValueError(f'Unexpected table counts: {counts}')
            print(f'{folder.name}: {counts[0]} ligands, {counts[1]} value groups')
    print(f'{folder.name}: verified {len(parts)} files')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check-only', action='store_true', help='Verify already restored data')
    args = parser.parse_args()
    for name in ('JESS/results', 'StabilityAtlas', 'StabilityAtlas_v2'):
        verify_folder(ROOT / name, args.check_only)
    print('PASS - Open StabilityAtlas_v2/atlas.html in your browser.')


if __name__ == '__main__':
    try:
        main()
    except (OSError, ValueError, sqlite3.Error, zipfile.BadZipFile) as exc:
        sys.exit(f'Check failed: {exc}. Back up any local changes before restoring to a new folder.')
