"""Strict molecular identity with explicit stereochemistry."""

from dataclasses import dataclass
from functools import lru_cache
import re


@dataclass(frozen=True)
class Structure:
    smiles: str
    key: str
    connectivity: str
    rings: int


@lru_cache(maxsize=32768)
def canonicalize(smiles: str) -> Structure:
    from rdkit import Chem

    options = Chem.SmilesParserParams()
    options.parseName = False
    mol = Chem.MolFromSmiles(smiles, options)
    if not mol or not mol.GetNumAtoms():
        raise ValueError("invalid_smiles")
    if any(s.specified != Chem.StereoSpecified.Specified for s in Chem.FindPotentialStereo(mol)):
        raise ValueError("unspecified_stereochemistry")
    key = Chem.MolToInchiKey(mol)
    if not key:
        raise ValueError("inchi_generation_failed")
    return Structure(Chem.MolToSmiles(mol), key, Chem.MolToSmiles(mol, isomericSmiles=False),
                     mol.GetRingInfo().NumRings())


def normalize(fields):
    f = fields.copy()
    if f["cpid"]:
        match = re.fullmatch(r"(?:PEPTIDE:CyclicPepedia:)?CP[-_ ]?(\d{1,5})", f["cpid"], re.I)
        if not match:
            raise ValueError("invalid_cpid")
        f["cpid"] = "CP" + match[1].zfill(5)
    if f["cid"]:
        match = re.fullmatch(r"(?:CID[: ]*)?0*([1-9][0-9]*)", f["cid"], re.I)
        if not match:
            raise ValueError("invalid_cid")
        f["cid"] = match[1]
    f["molecule_id"] = f["molecule_id"].upper()
    key = f["inchikey"].upper()
    if key and not re.fullmatch("[A-Z]{14}-[A-Z]{10}-[A-Z]", key):
        raise ValueError("invalid_inchikey")
    structure = canonicalize(f["smiles"]) if f["smiles"] else None
    state = f.get("cyclization_status", "").lower()
    if state and state not in {"linear", "cyclic", "unknown"}:
        raise ValueError("invalid_cyclization_status")
    if structure:
        if state == "cyclic" and not structure.rings:
            raise ValueError("ring_closure_mismatch")
        if key and key != structure.key:
            raise ValueError("inchikey_mismatch")
        f["smiles"], key = structure.smiles, structure.key
    f["inchikey"] = key
    return f, structure


def discrepancy(a: Structure, b: Structure):
    if a.rings != b.rings:
        return "ring_closure_mismatch"
    if a.connectivity != b.connectivity:
        return "connectivity_mismatch"
    if a != b:
        return "stereochemistry_or_isotope_mismatch"
    return ""
