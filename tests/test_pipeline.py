"""Checks for molecular identity and observation provenance."""

from importlib.util import find_spec
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from evidence_control import (
    EvidencePacket, InMemoryEvidenceStore, RequirementAwareRetriever, RuleBasedRequirementParser,
)
from evidence_control.data_preparation import read_export
from evidence_control.data_processing import process
from evidence_control.evidence_construction import export

EXPORTS = Path(__file__).resolve().parents[1] / "examples" / "exports"


class PipelineTests(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)

    def records(self, database, *rows):
        path = self.root / (database + ".jsonl")
        path.write_text("".join(json.dumps(row) + "\n" for row in rows), encoding="utf-8")
        return list(read_export(path, database, "v1"))

    def test_which_target_was_reported_for_actinomycin_d(self):
        result = process([
            *read_export(EXPORTS / "peptides.csv", "CyclicPepedia", "v1"),
            *read_export(EXPORTS / "assays.csv", "PubChem", "v1"),
        ])
        out = self.root / "packet"
        packet = export(result, out)
        restored = EvidencePacket.from_jsonl(out / "evidence.jsonl")
        self.assertEqual(packet.to_list(), restored.to_list())
        self.assertEqual(result.counts["cid_matches"], 2)
        self.assertEqual(len({a.observation_id for a in restored}), len(restored))
        question = RuleBasedRequirementParser().parse(
            "Which target was reported for Actinomycin D (CP00001) in assay AID 1347411?"
        )
        answer = RequirementAwareRetriever(InMemoryEvidenceStore(restored)).retrieve(question)
        atom, = answer.packet
        self.assertTrue(atom.qualifiers["target"].startswith("IFNB1"))
        self.assertEqual(atom.qualifiers["unit"], "")
        self.assertIn("ROW:PubChem:v1:assays.csv:3", atom.source_ids)
        self.assertEqual(atom.qualifiers["peptide_source"]["original"]["name"], "Actinomycin D")

    def test_repeated_rows_and_independent_measurements(self):
        peptide = self.records("CyclicPepedia", dict(peptide_id="cp-1", cid="CID 2019"))
        row = dict(cid=2019, aid=1346987, measurement_type="Potency", value=0)
        assays = self.records("PubChem", row, row, dict(row, record_id="repeat"), dict(row, value=None))
        result = process(peptide + assays)
        self.assertEqual(list(result.peptides), ["CP00001"])
        self.assertEqual(result.counts["observations"], 2)
        self.assertEqual(result.counts["duplicates"], 1)
        self.assertEqual(result.counts["excluded"], 1)
        self.assertEqual(process(peptide + assays[:1] + self.records(
            "CyclicPepedia", dict(cpid="CP2", cid=2019))).counts["ambiguous"], 1)

    @unittest.skipUnless(find_spec("rdkit"), "requires the chemistry extra")
    def test_only_unique_complete_structures_link(self):
        ring = "C[C@H]1NC(=O)CNC1=O"
        peptide = dict(cpid="CP1", smiles=ring, molecule_chembl_id="CHEMBL1")
        assay = dict(molecule_chembl_id="CHEMBL1", assay_chembl_id="CHEMBL2",
                     standard_type="Ki", standard_value="1", standard_units="nM",
                     canonical_smiles="O=C1NCC(=O)N[C@@H]1C")
        for smiles, reason in [
            (ring.replace("@", "@@"), "stereochemistry_or_isotope_mismatch"),
            (ring.replace("@", "").replace("[CH]", "C"), "unspecified_stereochemistry"),
            ("NCC(=O)NCC(=O)O", "ring_closure_mismatch"),
            ("O=C1NCC(=O)NC1", "connectivity_mismatch"),
        ]:
            with self.subTest(smiles=smiles):
                result = process(self.records("CyclicPepedia", peptide) +
                                 self.records("ChEMBL", dict(assay, canonical_smiles=smiles)))
                self.assertEqual(result.events[0]["reason"], reason)
                self.assertFalse(result.observations)
        linked = process(self.records("CyclicPepedia", peptide) + self.records("ChEMBL", assay))
        self.assertEqual(linked.observations[0][2], "molecule_id")
        self.assertEqual(linked.counts["inchikey_matches"], 1)
        reference = self.records("CyclicPepedia", dict(peptide, molecule_chembl_id=""))
        rows = self.records("ChEMBL", assay, dict(assay, molecule_chembl_id="CHEMBL3"))
        self.assertEqual(process(reference + rows[:1]).counts["exact_structure_matches"], 1)
        self.assertEqual(process(reference + rows).counts["ambiguous"], 2)
