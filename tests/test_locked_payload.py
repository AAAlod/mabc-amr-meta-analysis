"""Check Supplementary file 2 without changing it."""
from pathlib import Path
import csv
import hashlib
from openpyxl import load_workbook

root = Path(__file__).resolve().parents[1]
workbook = root / "input" / "Supplementary_file_2_Revised.xlsx"
assert workbook.is_file(), "Place Supplementary file 2 in input/"
config = dict((r["key"], r["value"]) for r in csv.DictReader(open(root / "config" / "analysis_config.csv", encoding="utf-8")))
assert hashlib.sha256(workbook.read_bytes()).hexdigest() == config["locked_xlsx_sha256"], workbook.name
wb = load_workbook(workbook, read_only=True, data_only=True)
rows = list(wb["Analysis_Endpoints"].values)
header, values = rows[0], rows[1:]
ix = {name: i for i, name in enumerate(header)}
assert len(values) == 2603
assert len({r[ix["Endpoint_ID"]] for r in values}) == 2603
assert len({r[ix["Canonical_Study_ID"]] for r in values}) == 188
assert all(0 <= float(r[ix["R"]]) <= float(r[ix["N"]]) for r in values)
assert sum(1 for _ in wb["Publication_Status"].values) - 1 == 189
print("PASS: Supplementary file 2 hash, endpoint identity, R/N and publication coverage")
