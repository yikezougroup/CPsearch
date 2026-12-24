# Preparing and checking exports

Start with a peptide catalogue and one row per measured endpoint in each
assay file. Export UTF-8 CSV or TSV with headers, or flat JSONL objects.
Join ChEMBL activities to molecule structures by molecule ID before import.
Keep the source release and any stable activity identifiers. A file name,
release and database together identify an input table.

```sh
python -m pip install ".[chemistry]"
cpsearch-build --cyclicpepedia peptides.csv snapshot-A --pubchem bioassays.tsv snapshot-B --chembl activities.jsonl snapshot-C --out output/run
```

Replace each snapshot label with the release or extraction date. Either
assay file can be omitted. Use the same RDKit version for repeat comparisons.

## Input columns

| Export | Required | Additional fields |
| --- | --- | --- |
| CyclicPepedia | `cpid` or `peptide_id`, one row per peptide | `name`, `function`, `target`, `family`, `biological_source`, `publication`, `support_id`, `cid`, `molecule_chembl_id`, `smiles`, `inchikey` |
| PubChem | `cid`, `aid`, `measurement_type`, `value` | `sid`, `assay_name`, `target`, `activity`, `unit`, `operation`, `pmid`, `isomeric_smiles`, `inchikey` |
| ChEMBL | `molecule_chembl_id`, `canonical_smiles`, `assay_chembl_id`, `standard_type`, `standard_value` | `activity_id`, `standard_units`, `standard_relation`, `target_chembl_id`, `document_chembl_id`, `standard_inchi_key` |

An optional `cyclization_status` column accepts `cyclic`, `linear` or
`unknown`. Conflicting explicit states block a link. A cyclic label on
a structure with no rings is rejected.

Use one measurement scale per file. Keep type, value, relation and unit on
the same scale. Header case and spaces are normalized. Blank cells, null,
NA, N/A and NaN become empty strings. Zero is a value. Units are never inferred.
Original fields remain in the packet for accepted evidence.

## Matching rules

1. Normalize CP identifiers to CP plus five digits and CIDs to positive
   integers. Duplicate rows collapse within a table. Supply distinct
   `record_id` or `activity_id` values for independent identical measurements.
   Conflicting rows with the same record ID are excluded together.
2. Link PubChem assays by unique CID assignment. Compare supplied structural
   information when present. A CID alone does not count as a structure match.
3. For peptides without a PubChem observation, look up ChEMBL cross-references
   or search by full standard InChIKey. Both records need SMILES. RDKit
   recomputes the key and canonical isomeric SMILES. Both must agree.
   Ring counts flag closure differences and full connectivity checks distinguish
   alternative closures. Ring presence alone cannot establish peptide cyclization.
   Unspecified potential stereocentres, conflicting keys and different molecular
   forms are excluded. Salts and tautomers are preserved without stripping or merging.
4. Require unique assignment in both directions for ChEMBL molecules and
   peptides. Multiple activities for one accepted pair remain separate.

## Output and review

- `evidence.jsonl` contains direct annotations and assay observations.
  Observation IDs hash database, version, table and stable record ID (or
  raw row content). Physical row positions remain in provenance. CSV and
  TSV positions count logical records starting at 2. JSONL uses line numbers.
- `issues.jsonl` lists source locations, rejection reasons and candidate CPIDs.
  Review ambiguous links against both source tables before correcting inputs.
- `report.json` counts input rows, successfully parsed rows, duplicates,
  exclusions, retained peptides, annotations and observations. Ambiguous rows
  are included in exclusions. CID, full-key and exact-structure counts describe
  accepted assay rows and can overlap. Peptides without observations still count.

The loader reads local tables. Matching and packet assembly run in memory.
Keep raw exports and generated files private when source terms restrict redistribution.
