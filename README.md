# CBD experimental powder diffraction · Same-file edition

## Dataset availability

**Download the PCDB dataset from Zenodo:** [10.5281/zenodo.25690533](https://doi.org/10.5281/zenodo.25690533).

This GitHub repository contains the source code, test scripts, and Python dependency list for the data extraction and validation workflow. The complete dataset and accompanying data documentation are distributed through Zenodo. References below to files in `dataset/`, `metadata/`, `reports/`, `config/`, and `raw/` refer to the dataset package rather than files hosted in this code repository. Download and extract the dataset to access those resources.


**1,405 observed series from 1,267 COD records** · 12,011,746 coordinate–intensity pairs · 1,259 distinct XY series by exact content

[Open the CSV](metadata/manifest.csv) · [Open the Excel copy](metadata/manifest.xlsx) · [See the workflow](reports/profile_selection_workflow.png) · [View one observed scan](dataset/CBD_000001/profile.png) · [Read the validation results](reports/final_validation.json)

## Comparing editions

This is a separate subset of the original 1,488 profiles. Each scan supplies its observed intensity and its explicit or reconstructed axis in **one CIF or one HKL**. Linked files can still supply descriptive metadata. The [ID comparison](metadata/original_to_same_file.csv) lists every original sample and its status. The [83 exclusions](reports/cross_file_pairs_rejected.csv) retain their original IDs in the comparison only. For example, COD 2021434 was CBD_000224 in the original. ID gaps are intentional.

The 385 HKL profiles include 292 with recorded coordinates in the observation loop, two using matching coordinate loops in the same block, and 91 reconstructed using range fields in the HKL itself. The corresponding CIF counts are 572, zero and 448. See the [HKL file audit](reports/HKL_screening_audit.csv) for the complete screen.

## Files in each sample folder

Each sample contains exactly four files. The original COD file supplies both the scan axis and observed intensities, `profile.xy` stores the numerical pairs, `profile.png` shows the scan, and `metadata.json` contains the metadata for that row.

The `file_roles(cif/hkl)` column identifies the single source in each sample directory. There are 1,020 CIF folders and 385 HKL folders. In the [extended manifest](metadata/CBD_manifest.csv), `profile_source_file` gives the exact filename and `source_profile_sha256` its checksum. All original deposits remain in `raw/` by COD ID for supporting metadata and provenance. The CIF acquisition fields and HKL acquisition fields in the extended records describe those deposits, even when only one file appears in the sample folder.

The [companion file list](reports/sample_source_changes.csv) records the 385 secondary CIFs and 35 secondary HKLs removed from sample folders. It gives the retained filename, archive location and checksum of each removed copy.

## Start with the manifest

The CSV has 28 fields. Column T gives the diffraction measurement temperature in kelvin. Column AA records the source of the phase count. Column AB records the radiation source. The column names `alpha` and `beta` have trailing spaces removed. Each `dataset/<sample_id>/metadata.json` contains all 28 fields from its row in `metadata/manifest.csv`, with the keys in header order. The additional JSON key `radiation_source_evidence` comes from the evidence CSV matched by sample ID. A populated `phase_count` is a JSON integer. Other fields retain the CSV strings, including decimal precision and empty strings for missing values. The Excel copy stores individual measurements as numbers for analysis.

The radiation sources comprise 181 laboratory X-ray, 329 synchrotron X-ray and 412 neutron profiles. The remaining 483 have an unknown source. See the [source rules and examples](reports/radiation_source_rules.md) for the evidence used and how missing information was handled.

The phase columns contain 363 single-phase and 188 multiphase profiles. The other 854 have empty class and count fields. The phase source indicates whether the evidence comes from CIF phase tags (532), a publication (19), or is unreported (854). See the [rules and examples](reports/classification_rules.md) for details.

Use `sample_id` to match rows to folders. A single `resource_id` can refer to several profiles. To distinguish raw and processed observations, look up the same sample ID in the extended manifest. The supplementary archive preserves the detailed JSON for each sample, including uncertainty values, omitted points, acquisition details and file checksums. The `profile_point_uncertainty` filename in the extended manifest refers to the record inside this archive.

Each row represents one observed array in a deposited scan. The CBD identifier names its folder in `dataset/`. One physical specimen can have several scans, phases or intensity fields. The 1,405 rows do not imply 1,405 independently measured specimens. An identical pattern can occur under multiple structural models. The [identical-profile list](metadata/identical_profiles.csv) groups exact matches and retains the COD relationships. If splitting the collection for evaluation, keep members of a shared group together.

| File | Contents |
| --- | --- |
| [manifest.csv](metadata/manifest.csv) | All 28 manifest fields in each sample JSON |
| [manifest.xlsx](metadata/manifest.xlsx) | Filled Excel template for this release |
| [CBD_manifest.csv](metadata/CBD_manifest.csv) | Extended fields including the observation source, measurement axis, uncertainty, range checks and provenance |
| [extended_metadata.zip](metadata/extended_metadata.zip) | Supplementary records at `<sample_id>/metadata.json` |
| [phase_mapping.csv](metadata/phase_mapping.csv) | CBD ID, COD ID, profile ID, diffraction resource, source block and intensity field |
| [source_files.csv](metadata/source_files.csv) | Source file size, retrieval details and SHA-256 for 1,267 CIFs and 303 HKLs |
| [publication_lookup.csv](metadata/publication_lookup.csv) | DOI lookups and availability of indexed abstracts |
| [phase_publications.csv](config/phase_publications.csv) | Reviewed sample-specific assignments from published evidence |
| [classification_evidence.csv](metadata/classification_evidence.csv) | Journal, chemical evidence, phase IDs, linked mass percentages, temperature tokens, radiation tags and uncertainties by sample |
| [Radiation source rules](reports/radiation_source_rules.md) | Per-scan classification, evidence and unknowns |
| [Classification and temperature rules](reports/classification_rules.md) | Decisions, units, evidence requirements and worked examples |
| [field_coverage.csv](metadata/field_coverage.csv) | How many values are present for each requested field |
| [cell_volume_check.csv](metadata/cell_volume_check.csv) | Reported and recomputed unit-cell volumes, differences and percentages |
| [profile_exclusions.csv](metadata/profile_exclusions.csv) | Reasons for excluding or consolidating candidate arrays, including cross-file pairs |
| [cod_inventory.sqlite](database/cod_inventory.sqlite) | Full COD inventory, historical archive index, HKL inventory, downloads, CBD profiles and mappings |

For example, [CBD_000001](dataset/CBD_000001/) includes the original COD file, [metadata](dataset/CBD_000001/metadata.json), [numeric scan](dataset/CBD_000001/profile.xy) and [observed plot](dataset/CBD_000001/profile.png). Originals are also organized by COD ID under `raw/`. Paths such as `profile_file` and `profile_source_file` are relative to the sample folder. Absolute paths in the provenance record describe the original build location. The ZIP contains the per-sample data, raw source directories, acquisition indexes and reports. The supplementary source paths are relative to the release root. The original acquisition cache is separate.

## Search coverage

The [live COD SQL inventory](https://wiki.crystallography.net/howtoquerycod/) was retrieved on 22 December 2026 UTC. It contains 535,261 entries, including 5,329 explicitly marked for powder diffraction. The search combined archive tag screening, current record retrieval and companion-file inspection. Titles and search terms did not determine inclusion.

The [official COD archive](https://www.crystallography.net/archives/cod-cifs-mysql.zip) had a 9 February 2025 modification date. Its ZIP directory and archive identifier were fetched online and matched to an existing complete content scan of 521,901 CIFs. The prior scan found 5,122 files with powder tags. All those IDs were in the live powder-method list. The 13,360 live IDs missing from that snapshot included 187 already in the powder list and 13,173 additional records. Those records were retrieved alongside the powder list, 19 supplementary candidates and two shared-file checks, for **18,523 fresh CIF downloads**.

The [COD REST API](https://wiki.crystallography.net/RESTful_API/) and the [University of Granada COD mirror](https://qiserver.ugr.es/cod/) supplied the CIF files. Every downloaded CIF parsed successfully. All 18,459 marked revisions matched the live inventory. The 64 files without revision markers contributed no accepted profiles. Every accepted CIF has a checked revision. The archive screen was reused for older entries outside the live candidate set. Revisions to those older non-powder entries were not all fetched again, so a newly added, unlabelled profile in that subset could be missed.

The primary existing COD mirror supplied 59,216 HKL files for screening. The supplemental scan checked 82 files including two overlapping IDs. The combined HKL index contains 59,296 distinct file IDs. Two active records linked to shared files and 30 unavailable records were confirmed retracted in the live catalogue. No active flagged HKL remained unresolved. The 303 HKL source files packaged with accepted records were copied from the existing COD mirror. Their original download timestamps remain blank. For [five fresh comparisons](reports/hkl_online_checks.json), COD returned the same revision and data block with different file headers.

## How the 5,122 archive tag hits become 1,405 profiles

See the [counted selection workflow](reports/profile_selection_workflow.png) and the [full selection rules](reports/profile_selection_rules.md). The 5,122 figure counts archive CIF files carrying at least one powder-diffraction tag. It includes instrument, phase and calculated-pattern metadata. It is a candidate-file count, while 1,405 counts accepted observation series after adding current COD records and requiring each observed array and its coordinates to come from the same file.

The full 2025 archive scan found 5,122 tag-bearing CIFs. Under the same-file coordinate/intensity rule, 1,224 COD entries and 1,362 profile rows qualify. The other 3,898 tag-hit IDs have no qualifying profile. Of those, 3,798 had no recognized observed-intensity loop, 13 had an observed loop without a qualifying coordinate/count pair, four lacked numeric observed pairs or were reflection-list-only, and 83 had an HKL intensity array whose axis was only present in a linked CIF. Those 83 cross-file pairs are excluded and listed in reports/cross_file_pairs_rejected.csv.

The live COD extension checked 13,360 IDs absent from the 2025 snapshot. It contributed 43 qualifying COD entries and profile rows. Thus 1,224 + 43 = 1,267 unique COD entries, while 1,362 + 43 = 1,405 profile rows. Several entries contain multiple scans or distinct raw and processed intensity arrays. The final rows are 1,020 CIF-sourced and 385 HKL-sourced series. Identical CIF/HKL copies within one COD record are kept once. Equivalent XY series in different COD records remain listed and are flagged.

## Profile selection and coordinates

| Observation or axis | Series |
| --- | ---: |
| Raw measurements | 825 |
| Processed observations | 580 |
| 2θ, degrees | 1,170 |
| Time of flight, µs | 228 |
| d-spacing, Å | 7 |

A series needs numeric measured counts, measured intensity or processed observed intensity and at least two distinct coordinates, all from the same CIF or HKL file. Coordinates may be explicit, in a same-file coordinate loop, or reconstructed from range fields in that source file. An associated file can be screened independently, but never supplies the missing axis or intensity data for another file. Calculated-only intensities, background-only arrays, Miller-index reflection lists and descriptions without usable observations are excluded. No grading or tiering is used. Eight duplicate source arrays were consolidated within the same COD record, preferring the CIF. Observations in different records and blocks are retained.

The XY format contains two space-separated columns without a header. It preserves the order and numeric precision of coordinate and intensity tokens. The supplementary archive stores parenthesized uncertainties. There is no normalization, smoothing, resampling or interpolation. In five series, 3,359 rows without valid pairs were omitted from XY. The archive retains their original tokens and one-based source row positions alongside the unmodified sources in the release.

The parser read 864 axes directly from observation loops and paired two more with same-length coordinate loops in the same source file and block. It reconstructed 539 grids using the reported minimum and increment with decimal arithmetic. The expected endpoint is the minimum plus the printed increment times the number of intervals. A difference up to one increment is allowed. Seven of those grids were accepted within the accumulated rounding error of the printed increment only when the independently declared count agreed exactly. This bound is half the last printed increment digit multiplied by the number of intervals. The exported step is never adjusted to force the final endpoint. Each comparison is recorded in range_validation.

Where an explicit acquisition axis and d-spacing coexist, the acquisition axis is preferred. Seven TOF instruments reported only d-spacing coordinates. Those rows retain the experimental mode `tof`, use the d-spacing values in XY and leave the time limits empty. Use `axis_min`, `axis_max` and `axis_unit` for limits in the actual stored units. All 235 TOF-mode rows have an empty single wavelength.

## Metadata and checks

Missing values stay blank. The `prob` field in the extended manifest records the reported radiation probe. Explicit instrument descriptions, reflection or transmission mount modes and source target element names are used where available. Nonpositive wavelength placeholders and detector names supplied as probe types remain in the supplementary archive. The target is expressed as an element symbol when unambiguous. The source is COD in all rows. The numeric resource ID identifies the diffraction record. The original journal appears in the evidence file. The publication DOI is present in 1,402 rows.

The [classification and temperature rules](reports/classification_rules.md) explain the 1,337 chemical classifications, 551 phase counts and matching single or multi labels, and 973 measured temperatures. The [row-level evidence](metadata/classification_evidence.csv) distinguishes values reported by the depositor from classifications inferred for CBD. A blank means there was insufficient evidence.

Reported cell volumes are preserved in Å³. The independently computed difference is recomputed minus reported, and the percentage uses the reported volume as denominator. The largest absolute difference was 0.03399%. The audit compared the trigonometric calculation with Gemmi for every row. It also reopened the original sources and checked every exported coordinate and intensity, all plots, checksums, mapping rows and SQLite integrity. See [validation](reports/final_validation.json), [source accounting](reports/source_accounting.json), [coverage](reports/profile_coverage.json) and [revision checks](reports/live_cif_revision_validation.json).

## Validation

Install the packages listed in requirements.txt in a Python environment. Run `python -m unittest discover -s tests -v` for the 43 tests. Run `python scripts/audit_output.py` to reparse each observation using only its listed source file, verify all exported points, and compare the retained identifiers and XY hashes against the original release. The [validation report](reports/final_validation.json) records the results.

The included acquisition and extraction scripts describe the build. Repeating the original acquisition requires the COD snapshot and source cache used for that build. The packaged data are sufficient for the release audit. The optional workflow renderer uses ReportLab, Arial and pdftoppm.

COD makes its data available under [CC0](https://wiki.crystallography.net/cod/). Please acknowledge the original measurements and follow the [COD citation guidance](https://wiki.crystallography.net/cod/citing/).
