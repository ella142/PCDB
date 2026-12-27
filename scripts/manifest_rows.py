"""Publish each CSV row with an integer count when a phase count was reported."""
import csv
import json
import os
from pathlib import Path
import re
from tempfile import NamedTemporaryFile
from zipfile import ZipFile

from crystal import FIELD_NAMES
from radiation import ALLOWED, UNKNOWN

ROOT = Path(__file__).resolve().parents[1]
COLUMNS = [key for key in FIELD_NAMES if key != "prob"]
MANIFEST = ROOT / "metadata" / "manifest.csv"
DETAILS = ROOT / "metadata" / "extended_metadata.zip"
EVIDENCE = ROOT / "metadata" / "classification_evidence.csv"


def has_current_header(path):
    if not path.is_file():
        return False
    with path.open("r", encoding="utf-8-sig", newline="") as stream:
        return next(csv.reader(stream), None) == COLUMNS


# Allow a locked older CSV to coexist with the updated copy on Windows.
if not has_current_header(MANIFEST) and has_current_header(MANIFEST.with_name('manifest_updated.csv')):
    MANIFEST = MANIFEST.with_name('manifest_updated.csv')


def read_rows(path=MANIFEST):
    with path.open("r", encoding="utf-8-sig", newline="") as stream:
        table = csv.DictReader(stream)
        if table.fieldnames != COLUMNS:
            raise ValueError(f"Unexpected headers in {path}")
        rows = {}
        for row in table:
            sid = row["sample_id"]
            if None in row or None in row.values() or not re.fullmatch(r"CBD_\d{6}", sid):
                raise ValueError(f"Invalid row ending at CSV line {table.line_num}")
            if sid in rows:
                raise ValueError(f"Duplicate sample ID {sid}")
            rows[sid] = row
    return rows


def json_row(row):
    """Keep exact CSV tokens except for a populated, positive integer phase count."""
    result = dict(row)
    count = row['phase_count']
    if count:
        if not re.fullmatch('[1-9][0-9]*', count) or row['phase_source'] not in ('cif','publication'):
            raise ValueError('Invalid phase evidence for ' + row['sample_id'])
        result['phase_count'] = int(count)
        if row['phase_class'] != ('single' if count == '1' else 'multi'):
            raise ValueError('Inconsistent phase class for ' + row['sample_id'])
    elif row['phase_class'] or row['phase_source'] != 'not_reported':
        raise ValueError('Incomplete phase fallback for ' + row['sample_id'])
    return result


def radiation_evidence():
    with EVIDENCE.open(encoding='utf-8-sig', newline='') as f:
        records = list(csv.DictReader(f))
    lookup = {r['sample_id']:r for r in records}
    if len(lookup)!=len(records):
        raise ValueError('Duplicate sample IDs in source evidence')
    return lookup


def sample_json(row, evidence):
    """Keep a single new manifest column. Attach its evidence to the matching JSON."""
    result = json_row(row)
    label = row['radiation_source']
    reason = evidence['radiation_source_evidence']
    if (row['sample_id']!=evidence['sample_id'] or label not in ALLOWED or
            label!=evidence['radiation_source'] or not reason or
            (label==UNKNOWN) != (reason=='not_reported')):
        raise ValueError('Inconsistent radiation metadata for '+row['sample_id'])
    result['radiation_source_evidence'] = reason
    return result


def save_row(path, row):
    with NamedTemporaryFile(dir=path.parent, suffix=".tmp", delete=False) as temp:
        staged = Path(temp.name)
        temp.write((json.dumps(row, ensure_ascii=False, indent=2) + "\n").encode("utf-8"))
    try:
        if list(json.loads(staged.read_bytes()).items()) != list(row.items()):
            raise ValueError(f"JSON round trip failed for {path}")
        os.replace(staged, path)
    finally:
        staged.unlink(missing_ok=True)


def publish(*, initial_conversion=False):
    rows = read_rows()
    base = ROOT / "dataset"
    if not rows or set(rows) != {d.name for d in base.iterdir() if d.is_dir()}:
        raise ValueError("The CSV and dataset have different sample IDs")
    if base.resolve(strict=True) != base:
        raise ValueError("Unexpected linked dataset directory")
    paths = {sid: base / sid / "metadata.json" for sid in rows}
    evidence = radiation_evidence()
    if set(evidence)!=set(rows):
        raise ValueError('Evidence and manifest sample IDs differ')
    data_rows = {sid: sample_json(row,evidence[sid]) for sid, row in rows.items()}
    # Preflight all IDs and the complete archive before replacing any file.
    with ZipFile(DETAILS) as archive:
        if sorted(archive.namelist()) != sorted(f"{sid}/metadata.json" for sid in rows):
            raise ValueError("Missing or duplicate supplementary records")
        for sid, path in paths.items():
            if path.resolve() != path or not path.parent.is_dir():
                raise ValueError(f"Unexpected sample path {path}")
            data = archive.read(f"{sid}/metadata.json")
            detail = json.loads(data)
            if any(str(detail[k]) != str(v) for k,v in data_rows[sid].items()):
                raise ValueError(f"Supplementary data differs from CSV for {sid}")
            if initial_conversion and data != path.read_bytes():
                raise ValueError(f"Prior JSON has changed since backup for {sid}")
    for sid, path in paths.items():
        save_row(path, data_rows[sid])
    for sid, path in paths.items():
        if list(json.loads(path.read_bytes()).items()) != list(data_rows[sid].items()):
            raise ValueError(f"CSV/JSON mismatch for {sid}")
    print(f"Verified {len(rows)} CSV rows and matching sample JSON files.")


if __name__ == "__main__":
    publish()

