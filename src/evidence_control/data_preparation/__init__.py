"""Read versioned, flat database exports without changing raw values."""

import csv
import json
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator

from ..audit import stable_hash

DATABASES = ("CyclicPepedia", "PubChem", "ChEMBL")
ALIASES = {
    "cpid": ("peptide_id", "cyclicpepedia_id"),
    "cid": ("pubchem_cid", "pubchem_compound_cid"),
    "molecule_id": ("molecule_chembl_id", "chembl_id"),
    "inchikey": ("standard_inchi_key", "standard_inchikey", "inchi_key"),
    "smiles": ("isomeric_smiles", "canonical_smiles"),
    "record_id": ("activity_id", "row_id"),
    "assay_id": ("aid", "assay_chembl_id", "pubchem_aid"),
    "measurement_type": ("standard_type", "activity_type"),
    "value": ("standard_value", "activity_value"),
    "unit": ("standard_units", "units"),
    "operation": ("standard_relation", "relation"),
    "activity_label": ("activity", "activity_outcome"),
    "target": ("target_name", "target_chembl_id"),
    "publication": ("pmid", "document_chembl_id", "doi"),
}


@dataclass(frozen=True)
class Record:
    database: str
    version: str
    table: str
    line: int
    raw: dict
    fields: dict[str, str]
    error: str = ""

    @property
    def origin(self):
        return f"ROW:{self.database}:{self.version}:{self.table}:{self.line}"

    @property
    def identity(self):
        key = self.fields.get("record_id") or stable_hash(self.raw)
        return self.database, self.version, self.table, key


def _fields(raw):
    fields = {}
    for header, value in raw.items():
        if not header or isinstance(value, (dict, list)):
            raise ValueError("invalid_columns")
        key = re.sub(r"[^a-z0-9]+", "_", header.lower()).strip("_")
        if not key or key in fields:
            raise ValueError("duplicate_or_empty_column")
        text = "" if value is None else str(value).strip()
        fields[key] = "" if text.lower() in {"na", "n/a", "null", "nan"} else text
    if fields.get("standard_value"):
        for key, standard in (("value", "standard_value"), ("measurement_type", "standard_type"),
                              ("unit", "standard_units"), ("operation", "standard_relation")):
            fields[key] = fields.get(standard, "")
        fields.pop("units", None)
        fields.pop("relation", None)
        fields.pop("activity_type", None)
    for key, aliases in ALIASES.items():
        values = [fields.get(k) for k in (key, *aliases) if fields.get(k)]
        if key in {"cpid", "cid", "molecule_id", "inchikey", "assay_id"} and len(set(values)) > 1:
            raise ValueError(f"conflicting_{key}")
        fields[key] = next(iter(values), "")
    return fields


def read_export(path: str | Path, database: str, version: str) -> Iterator[Record]:
    path = Path(path)
    if database not in DATABASES or not version.strip():
        raise ValueError("Specify the database and a nonempty release or snapshot.")
    if path.suffix.lower() not in {".csv", ".tsv", ".jsonl"}:
        raise ValueError("Expected CSV, TSV or JSONL")
    with path.open(encoding="utf-8-sig", newline="") as handle:
        lines = path.suffix.lower() == ".jsonl"
        if lines:
            rows = handle
        else:
            rows = csv.DictReader(handle, delimiter="\t" if path.suffix.lower() == ".tsv" else ",")
            headers = rows.fieldnames or []
            if not headers or len(headers) != len(set(headers)):
                raise ValueError(f"Missing or duplicate headers in {path.name}")
        for index, item in enumerate(rows, 1 if lines else 2):
            if lines and not item.strip():
                continue
            try:
                raw = json.loads(item) if lines else item
                if not isinstance(raw, dict):
                    raise ValueError("expected_object")
                fields = _fields(raw)
            except ValueError as exc:
                yield Record(database, version, path.name, index, {}, {}, str(exc))
            else:
                yield Record(database, version, path.name, index, raw, fields)
