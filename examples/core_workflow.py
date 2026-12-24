"""Retrieve each recorded function and assay with its supporting evidence."""
from dataclasses import replace
from pathlib import Path

from evidence_control import (
    Claim, ClaimPermissionChecker, EvidenceClass, EvidencePacket,
    InMemoryEvidenceStore, RequirementAwareRetriever, RuleBasedRequirementParser,
)


SCREENS = {
    "1346987": "P-glycoprotein substrate screen",
    "1347411": "interferon screen",
    "217086": "vasopressin V1a binding assay",
    "549467": "COS1 cell assay",
}


def run():
    outputs = []
    for filename in ('actinomycin_d.jsonl', 'oxytocin.jsonl'):
        packet = EvidencePacket.from_jsonl(Path(__file__).parent / 'data' / filename)
        name = {"actinomycin_d.jsonl": "Actinomycin D", "oxytocin.jsonl": "Oxytocin"}[filename]
        for atom in packet:
            cpid = atom.subject_id.rsplit(':', 1)[-1]
            assay = atom.evidence_class == EvidenceClass.ASSAY
            if assay:
                q = atom.qualifiers
                question = (f'What value and target were reported for {name} in the {SCREENS[q["aid"]]}, '
                            'and which publication describes the assay?')
                target = q["target"] or "target unreported"
                answer = f'{q["measurement_type"]} {q["value"]} {q["unit"] or "(unit unreported)"}, {target}, PMID {q["pmid"]}'
                atom = replace(atom, qualifiers={**q, "assay_id": q["aid"]})
            else:
                question = f'What function is recorded for {name}?'
                answer = atom.object_value
            frame = RuleBasedRequirementParser().parse(question.replace(name, cpid))
            if assay:
                frame = replace(frame, assay_id=q["aid"])
            result = RequirementAwareRetriever(InMemoryEvidenceStore([atom])).retrieve(frame)
            claim = Claim('exact-record', atom.subject_id, atom.predicate, atom.object_value,
                          (atom.atom_id,), 'assay_context' if assay else 'database_fact')
            permission = ClaimPermissionChecker().check(claim, result.packet)
            outputs.append({
                'example': filename, 'question': question, 'answer': answer,
                'semantic_frame': {'entity_id': frame.entity_id, 'goal': frame.goal,
                                   'assay_id': frame.assay_id, 'requirements': frame.names},
                'operations': result.operations, 'stop_reason': result.stop_reason,
                'sufficiency': result.sufficiency.to_dict(),
                'claim_allowed': permission.allowed, 'permission_reason': permission.reason,
                'evidence': result.packet.to_list(),
            })
    return outputs


if __name__ == '__main__':
    for row in run():
        print(row["question"], row["answer"], "", sep="\n")
