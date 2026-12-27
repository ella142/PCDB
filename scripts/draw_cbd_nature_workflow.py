"""Build an editable, double-column schematic from the archived CBD counts."""
from __future__ import annotations

import csv
import json
import sqlite3
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

from PIL import ImageFont

project = Path(__file__).resolve().parents[1]
report = project / "reports"
output = report / "nature_figures"
output.mkdir(exist_ok=True)
base = output / "CBD_profile_selection"
coverage = json.loads((report / "profile_coverage.json").read_text(encoding="utf-8"))
source_audit = json.loads((report / "source_accounting.json").read_text(encoding="utf-8"))


def read_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as file:
        return list(csv.DictReader(file))


hkl_audit = read_rows(report / "HKL_screening_audit.csv")
rows = read_rows(project / "metadata" / "CBD_manifest.csv")
status = Counter(r["status"] for r in hkl_audit)
profiles = Counter(r["source_role"] for r in rows)
entries = {file_type: {r["cod_id"] for r in rows if r["source_role"] == file_type}
           for file_type in profiles}
observations = Counter(r["observation_source"] for r in rows)
hkl_observations = Counter(r["observation_source"] for r in rows if r["source_role"] == "hkl")
with sqlite3.connect((project / "database" / "cod_inventory.sqlite").as_uri() + "?mode=ro",
                     uri=True) as inventory:
    current = {cod_id for (cod_id,) in inventory.execute(
        "SELECT cod_id FROM cod_inventory WHERE live_inventory=1 AND archive_member=0"
    )}
    archived_powder = {cod_id for (cod_id,) in inventory.execute(
        "SELECT cod_id FROM cod_inventory WHERE archive_member=1 AND prior_archive_pd_hit=1"
    )}
recent = Counter(r["source_role"] for r in rows if r["cod_id"] in current)
early = Counter(r["source_role"] for r in rows if r["cod_id"] in archived_powder)
tagged_hkl = len(hkl_audit)
observed_hkl = sum(int(r["observed_loops_checked"]) > 0 for r in hkl_audit)
cif_pool = source_audit["downloaded_current_CIF_files"]
archive_size = coverage["historic_2025_archive_CIF_count"]
archive_hits = coverage["historic_archive_pd_tag_CIF_count"]
hkls = source_audit["distinct_HKL_file_IDs"]
validated_hkl = status["retained HKL"]
invalid_hkl = status["excluded"]
duplicate_hkl = status["duplicate retained from CIF"]
cross_file_hkl = status["cross-file axis/intensity join prohibited"]
nentries = len(set.union(*entries.values()))
assert len(entries["cif"] & entries["hkl"]) == 0
assert sum(int(r["profiles_from_hkl"]) for r in hkl_audit) == profiles["hkl"]
assert validated_hkl == len(entries["hkl"])
assert observed_hkl == validated_hkl + invalid_hkl + duplicate_hkl + cross_file_hkl
assert hkls == (source_audit["HKLs_in_primary_mirror"] + source_audit["other_HKLs_scanned"]
                - source_audit["primary_mirror_overlap_with_supplement"])
assert nentries == coverage["distinct_COD_ids"] and len(rows) == coverage["accepted_profile_rows"]

W, H = 518.7, 324.0
ink, edge, subtle, accent = "#162328", "#69767B", "#F5F7F7", "#C7E8E3"
white = "#FFFFFF"
svg = ET.Element("svg", {"xmlns": "http://www.w3.org/2000/svg", "width": f"{W}pt",
                         "height": f"{H}pt", "viewBox": f"0 0 {W} {H}",
                         "role": "img", "aria-labelledby": "figure-title"})
ET.SubElement(svg, "title", id="figure-title").text = "Screening COD CIF and HKL files for experimental profiles"
ET.SubElement(svg, "desc").text = (
    f"Independent file screens and shared profile validation produced {len(rows)} "
    f"retained experimental powder diffraction profiles across {nentries} COD entries."
)


def element(parent, name, **kw):
    return ET.SubElement(parent, name, {k.replace("_", "-"): str(v) for k, v in kw.items()})


def rect(parent, x, y, w, h, fill, stroke="none", sw=0.6):
    element(parent, "rect", x=x, y=y, width=w, height=h, rx=2.4,
            fill=fill, stroke=stroke, stroke_width=sw)


def label(parent, text, x, baseline, size=6.4, bold=False, anchor="start", available=None):
    if available:
        font = ImageFont.truetype("arialbd.ttf" if bold else "arial.ttf", round(size * 8))
        measured = font.getlength(text) / 8
        if measured > available:
            raise ValueError(f"Label exceeds available space: {text} ({measured:.1f} > {available})")
    element(parent, "text", x=x, y=baseline, text_anchor=anchor,
            font_family="Arial, Helvetica, sans-serif", font_size=size,
            font_weight="700" if bold else "400", fill=ink).text = text


def connector(name, x, top, bottom):
    group = element(svg, "g", id=f"e:{name}")
    element(group, "line", x1=x, x2=x, y1=top, y2=bottom - 4,
            stroke=edge, stroke_width=0.75)
    element(group, "polygon", points=f"{x-2.5},{bottom-5} {x+2.5},{bottom-5} {x},{bottom}",
            fill=edge)


def step(number, title, baseline):
    group = element(svg, "g", id=f"step-{number}")
    element(group, "circle", cx=14, cy=baseline-2.2, r=4.3,
            fill=white, stroke=edge, stroke_width=0.55)
    label(group, str(number), 14, baseline-0.35, 5.4, True, "middle", 7)
    label(group, title, 24, baseline, 7, True, available=479)


def node(name, x, y, w, h, title, details, fill=subtle, stroke="#A4B3B6", title_y=14):
    group = element(svg, "g", id=f"n:{name}")
    rect(group, x, y, w, h, fill, stroke)
    tx = x + w / 2
    label(group, title, tx, y + title_y, 7, True, "middle", w-18)
    for i, detail in enumerate(details):
        label(group, detail, tx, y + title_y + 12 + 10 * i, 6.3, False, "middle", w-18)


element(svg, "rect", width=W, height=H, fill=white)
L, R, bw = 9.7, 266.0, 243.0
middle = W / 2
left_c, right_c = L + bw / 2, R + bw / 2
step(1, "Find candidate COD files", 15)
node("cif-screen", L, 23, bw, 75, "CIF screening",
     [f"{archive_size:,} CIFs in the 2025 archive · {archive_hits:,} tagged",
      f"{cif_pool:,} candidate CIFs checked in the live update",
      f"The update included {len(current):,} IDs absent from the archive"], white)
node("hkl-screen", R, 23, bw, 75, "HKL screening",
     [f"{hkls:,} HKL file IDs screened across the mirror and supplements",
      f"{tagged_hkl:,} file IDs with powder tags",
      f"{observed_hkl:,} file IDs with recognized observed-intensity loops"], white)
for key, x in [("cif", left_c), ("hkl", right_c)]:
    connector(f"{key}-to-validation", x, 98, 121)
step(2, "Validate profiles", 114)
node("common-validation", L, 121, W-2*L, 60,
     "Require observed intensities and scan coordinates in the same file",
     ["Use a recorded axis (2θ, TOF, d or Q) or verify the point count against a range and increment in that file.",
      "Exclude calculated curves alone, reflection lists alone and any scan requiring a second file for its axis."], title_y=18)
for key, x in [("cif", left_c), ("hkl", right_c)]:
    connector(f"validation-to-{key}", x, 181, 204)
step(3, "Record profile sources", 197)
node("cif-output", L, 204, bw, 63,
     f"{profiles['cif']:,} CIF-sourced profiles from {len(entries['cif']):,} COD entries",
     [f"{duplicate_hkl} matching CIF and HKL series counted once each.",
      "Each duplicate pair contributed its CIF copy."], title_y=20)
node("hkl-output", R, 204, bw, 63,
     f"{profiles['hkl']:,} HKL-sourced profiles from {len(entries['hkl']):,} COD entries",
     [f"{hkl_observations['raw measurement']} raw measurements and {hkl_observations['processed observation']} processed observations",
      f"{cross_file_hkl} needed a separate CIF for the axis. {invalid_hkl} failed other checks."], title_y=20)
for key, x in [("cif", left_c), ("hkl", right_c)]:
    connector(f"{key}-to-cbd", x, 267, 283)
node("cbd-manifest", L, 283, W-2*L, 32,
     f"CBD manifest   |   {len(rows):,} retained profile rows across {nentries:,} COD entries",
     [f"{observations['raw measurement']:,} raw measurements and {observations['processed observation']:,} processed observations"],
     fill=accent, stroke="#64A39C", title_y=13)

ET.indent(svg, space="  ")
ET.ElementTree(svg).write(base.with_suffix(".svg"), encoding="utf-8", xml_declaration=True)
print(base.with_suffix(".svg"))

items = [
    ("2025 archive", "CIFs screened", archive_size),
    ("2025 archive", "CIFs with powder tags", archive_hits),
    ("Live update", "candidate CIFs examined", cif_pool),
    ("HKL screening", "primary mirror file IDs", source_audit["HKLs_in_primary_mirror"]),
    ("HKL screening", "supplemental file IDs", source_audit["other_HKLs_scanned"]),
    ("HKL screening", "overlapping file IDs", source_audit["primary_mirror_overlap_with_supplement"]),
    ("HKL screening", "distinct file IDs", hkls),
    ("HKL screening", "file IDs with powder tags", tagged_hkl),
    ("HKL screening", "file IDs with recognized observed-intensity loops", observed_hkl),
    ("HKL selection", "cross-file coordinate/intensity pairs excluded", cross_file_hkl),
    ("HKL selection", "file IDs failing numeric or axis checks", invalid_hkl),
    ("HKL selection", "file IDs with duplicate series retained from CIF", duplicate_hkl),
    ("HKL selection", "COD entries with retained HKL profiles", len(entries["hkl"])),
    ("HKL selection", "HKL profiles retained", profiles["hkl"]),
    ("HKL selection", "raw HKL profiles", hkl_observations["raw measurement"]),
    ("HKL selection", "processed HKL profiles", hkl_observations["processed observation"]),
    ("CIF selection", "COD entries with retained CIF profiles", len(entries["cif"])),
    ("CIF selection", "CIF profiles retained", profiles["cif"]),
    ("2025 archive group", "CIF-sourced profiles", early["cif"]),
    ("2025 archive group", "HKL-sourced profiles", early["hkl"]),
    ("Live extension", "CIF-sourced profiles", recent["cif"]),
    ("Live extension", "HKL-sourced profiles", recent["hkl"]),
    ("CBD manifest", "total COD entries", nentries),
    ("CBD manifest", "total profile rows", len(rows)),
    ("CBD manifest", "raw measurement profiles", observations["raw measurement"]),
    ("CBD manifest", "processed observation profiles", observations["processed observation"]),
]
with (output / "CBD_profile_selection_source_data.csv").open("w", encoding="utf-8", newline="") as file:
    writer = csv.writer(file)
    writer.writerow(["stage", "metric", "count"])
    writer.writerows(items)
