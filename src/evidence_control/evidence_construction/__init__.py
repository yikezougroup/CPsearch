"""Build source-qualified packets from resolved peptide and assay rows."""

import json
from pathlib import Path

from .. import EvidenceAtom, EvidenceClass, EvidencePacket, stable_hash
from ..data_processing import Result, Row
from ..requirements import ATTRIBUTE_PREDICATES


def _context(row: Row):
    source = row.source
    return dict(source_database=source.database, source_version=source.version,
                source_table=source.table, source_row_id=str(source.line),
                original=source.raw, canonical_smiles=row.fields["smiles"],
                inchikey=row.fields["inchikey"])


def build_packet(result: Result) -> EvidencePacket:
    packet = EvidencePacket()
    for cpid, peptide in result.peptides.items():
        for attribute, predicate in {"name": "HAS_NAME", **ATTRIBUTE_PREDICATES}.items():
            value = peptide.fields.get(attribute)
            if not value:
                continue
            atom_id = "STMT:" + stable_hash([peptide.source.identity, predicate])
            context = _context(peptide)
            context["publication"] = peptide.fields["publication"]
            if peptide.fields.get("support_id"):
                context["support_id"] = peptide.fields["support_id"]
            packet.add(EvidenceAtom(atom_id, f"PEPTIDE:CyclicPepedia:{cpid}", predicate, value,
                                    EvidenceClass.DIRECT, (peptide.source.origin,), atom_id, context))

    for peptide, row, route in result.observations:
        cpid = peptide.fields["cpid"]
        observation = "ASSAY:" + stable_hash(row.source.identity)
        context = _context(row)
        f = row.fields
        for key in ("assay_id", "assay_name", "measurement_type", "operation", "value", "unit",
                    "activity_label", "target", "publication", "pmid", "sid", "cid", "molecule_id"):
            context[key] = f.get(key, "")
        context.update(observation_id=observation, match_route=route,
                       peptide_source=_context(peptide),
                       unit_status="reported" if f["unit"] else "not_available_in_source_export")
        if row.source.database == "PubChem":
            context["aid"] = f["assay_id"]
        sources = [row.source.origin, peptide.source.origin]
        for key in ("aid", "pmid"):
            if context.get(key):
                sources.append(f"{key.upper()}:{context[key]}")
        value = "; ".join(f[k] for k in ("measurement_type", "operation", "value", "unit",
                                        "activity_label", "target"))
        packet.add(EvidenceAtom(observation, f"PEPTIDE:CyclicPepedia:{cpid}", "ASSAY_CONTEXT",
                                value, EvidenceClass.ASSAY, tuple(sources), observation, context))
    return packet


def export(result: Result, directory: str | Path) -> EvidencePacket:
    packet = build_packet(result)
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=False)
    packet.write_jsonl(directory / "evidence.jsonl")
    with (directory / "issues.jsonl").open("w", encoding="utf-8") as handle:
        for event in result.events:
            handle.write(json.dumps(event, ensure_ascii=False) + "\n")
    report = dict(result.counts, annotations=len(packet) - len(result.observations))
    (directory / "report.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return packet
