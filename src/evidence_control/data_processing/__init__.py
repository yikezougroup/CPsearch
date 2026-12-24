"""Resolve molecular identity before assigning individual assay rows."""

from collections import Counter, defaultdict
from dataclasses import dataclass, field
from typing import Iterable

from ..data_preparation import Record
from .structure import Structure, discrepancy, normalize


@dataclass
class Row:
    source: Record
    fields: dict[str, str]
    structure: Structure | None


@dataclass
class Result:
    peptides: dict[str, Row] = field(default_factory=dict)
    observations: list[tuple[Row, Row, str]] = field(default_factory=list)
    events: list[dict] = field(default_factory=list)
    counts: Counter = field(default_factory=lambda: Counter(dict.fromkeys(
        "raw parsed duplicates excluded ambiguous cid_matches inchikey_matches "
        "exact_structure_matches peptides observations".split(), 0)))

    def reject(self, source, reason, candidates=()):
        self.events.append(dict(source=source.origin, reason=reason, candidates=sorted(candidates)))
        self.counts["duplicates" if reason == "duplicate" else "excluded"] += 1
        if reason.startswith("ambiguous"):
            self.counts["ambiguous"] += 1


def _prepare(records, result):
    groups = defaultdict(list)
    for record in records:
        result.counts["raw"] += 1
        if record.error:
            result.reject(record, record.error)
            continue
        result.counts["parsed"] += 1
        groups[record.identity].append(record)
    for group in groups.values():
        first = group[0]
        if any(item.raw != first.raw for item in group):
            for item in group:
                result.reject(item, "conflicting_record_id")
            continue
        for item in group[1:]:
            result.reject(item, "duplicate")
        try:
            fields, structure = normalize(first.fields)
            if first.database == "CyclicPepedia":
                if not fields["cpid"]:
                    raise ValueError("missing_cpid")
            elif not all(fields[k] for k in ("measurement_type", "value", "assay_id")):
                raise ValueError("incomplete_measurement")
            elif first.database == "ChEMBL" and not (fields["molecule_id"] and structure):
                raise ValueError("missing_molecule_or_structure")
            elif first.database == "PubChem" and not fields["cid"]:
                raise ValueError("missing_cid")
        except ValueError as exc:
            result.reject(first, str(exc))
            continue
        yield Row(first, fields, structure)


def _check(peptide, assay):
    a, b = peptide.fields, assay.fields
    states = {f.get("cyclization_status", "").lower() for f in (a, b)}
    if states == {"linear", "cyclic"}:
        return "cyclization_conflict"
    if assay.source.database == "ChEMBL" and a["molecule_id"] and a["molecule_id"] != b["molecule_id"]:
        return "conflicting_molecule_id"
    if a["cid"] and b["cid"] and a["cid"] != b["cid"]:
        return "conflicting_cid"
    if peptide.structure and assay.structure:
        return discrepancy(peptide.structure, assay.structure)
    if assay.source.database == "ChEMBL" or assay.structure:
        return "missing_reference_structure"
    if b["inchikey"] and a["inchikey"] != b["inchikey"]:
        return "unverified_inchikey"
    return ""


def process(records: Iterable[Record]) -> Result:
    result = Result()
    references = defaultdict(list)
    assays = []
    for row in _prepare(records, result):
        if row.source.database == "CyclicPepedia":
            references[row.fields["cpid"]].append(row)
        else:
            assays.append(row)

    index = {k: defaultdict(set) for k in ("cid", "inchikey", "molecule_id")}
    for cpid, rows in references.items():
        if len(rows) > 1:
            for row in rows:
                result.reject(row.source, "ambiguous_reference", [cpid])
            continue
        result.peptides[cpid] = rows[0]
        for key in index:
            value = rows[0].fields[key]
            if value:
                index[key][value].add(cpid)

    links = []
    owners = defaultdict(set)
    molecules = defaultdict(set)
    cid_linked = set()
    for row in sorted(assays, key=lambda r: r.source.database != "PubChem"):
        f = row.fields
        pubchem = row.source.database == "PubChem"
        if pubchem:
            route, molecule = "cid", f["cid"]
        else:
            molecule = f["molecule_id"]
            route = "molecule_id" if molecule in index["molecule_id"] else "inchikey"
        candidates = index[route].get(f[route], set())
        if not pubchem:
            candidates = candidates - cid_linked
        if not candidates:
            result.reject(row.source, "no_eligible_reference")
            continue
        checks = {p: _check(result.peptides[p], row) for p in candidates}
        valid = [p for p in checks if not checks[p]]
        if len(valid) != 1:
            reason = "ambiguous_peptide" if valid else ",".join(sorted(set(checks.values())))
            result.reject(row.source, reason, candidates)
            continue
        cpid = valid[0]
        if f["cpid"] and f["cpid"] != cpid:
            result.reject(row.source, "conflicting_cpid", candidates)
            continue
        if pubchem:
            cid_linked.add(cpid)
        else:
            owners[molecule].add(cpid)
            molecules[cpid].add(molecule)
        links.append((cpid, row, route))

    for cpid, row, route in links:
        peptide = result.peptides[cpid]
        if route != "cid":
            ids = owners[row.fields["molecule_id"]]
            if len(ids) > 1 or len(molecules[cpid]) > 1:
                result.reject(row.source, "ambiguous_molecule", ids)
                continue
        else:
            result.counts["cid_matches"] += 1
        if row.fields["inchikey"] and row.fields["inchikey"] == peptide.fields["inchikey"]:
            result.counts["inchikey_matches"] += 1
        if row.structure and peptide.structure:
            result.counts["exact_structure_matches"] += 1
        result.observations.append((peptide, row, route))
    result.counts.update(peptides=len(result.peptides), observations=len(result.observations))
    return result
