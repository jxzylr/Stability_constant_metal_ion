"""Recover the SC-Database page's linked reports at a fixed upstream revision."""
import csv
import hashlib
from pathlib import Path
import re
import sys
import urllib.request

ROOT = Path(__file__).resolve().parents[1]
PDF = ROOT / "origin_pdf"
MANIFEST = PDF / "sources.csv"
REV = "903530f2a347717d0d783d21086830f5f1da9043"
RAW = f"https://raw.githubusercontent.com/equilibriumdata/equilibriumdata.github.io/{REV}/"
SITE = "https://equilibriumdata.github.io/"
LIMITS = {"Cu": "Cu(II) 4999/10906", "Ni": "4999/6750", "Zn": "4999/6107"}


def category(element):
    if element in {"Cl", "Br", "Se"}:
        return "nonmetal"
    if element in {"B", "Si", "Ge", "As", "Sb", "Te"}:
        return "metalloid"
    return "metal"


def digest(data):
    return hashlib.sha256(data).hexdigest()


def verify():
    with MANIFEST.open(encoding="utf-8-sig") as f:
        sources = list(csv.DictReader(f))
    assert len(sources) == len({r["file"] for r in sources}) == 86
    for row in sources:
        path = PDF / row["file"]
        assert digest(path.read_bytes()) == row["sha256"], path
    return sources


def restore(checkout=None):
    def read(path):
        if checkout:
            return (Path(checkout) / path).read_bytes()
        with urllib.request.urlopen(RAW + path, timeout=90) as response:
            return response.read()

    paths = re.findall(r'href="(docs/IUPAC/[A-Za-z]+\.pdf)"', read("sc-database.md").decode())
    assert len(paths) == len(set(paths)) == 86
    PDF.mkdir(exist_ok=True)
    hashes = {}
    if MANIFEST.exists():
        with MANIFEST.open(encoding="utf-8-sig") as f:
            hashes = {r["file"]: r["sha256"] for r in csv.DictReader(f)}
    rows = []
    for path in paths:
        target = PDF / Path(path).name
        element = target.stem
        data = read(path)
        assert data.startswith(b"%PDF-") and b"%%EOF" in data[-1024:], path
        if hashes and digest(data) != hashes[target.name]:
            raise ValueError(f"Upstream checksum mismatch: {path}")
        if target.exists():
            if target.read_bytes() != data:
                raise ValueError(f"Local file differs, refusing to overwrite: {target}")
        else:
            target.write_bytes(data)
        rows.append(dict(file=target.name, category=category(element), source_url=SITE+path,
                         pinned_url=RAW+path, bytes=len(data), sha256=digest(data),
                         known_export_limit=LIMITS.get(element, "")))
    with MANIFEST.open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Verified {len(verify())} PDFs")


if __name__ == "__main__":
    restore(*sys.argv[1:])
