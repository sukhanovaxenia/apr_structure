# Input contract

JSON and YAML study configurations are accepted. Paths resolve relative to the
config file, not the terminal's working directory. Schema version is 1.

## Reference and predictions

`reference_fasta` is a multifasta with unique IDs and standard 20-letter amino
acid sequences. `apr.regions` is the original supplied table.
`apr.prediction_config` must contain amyloscope `proteins` entries with exact
sequences, or use `apr.prediction_fasta`. The entire prediction sequence is
checked, not just the APR peptide. ID changes need an explicit `apr.id_map`.

Default source columns: Protein, Start, End, Region, Class, Tools, Locus.
Override them using keys `protein`, `start`, `end`, `sequence`, `confidence`,
`tools`, `locus` inside `apr.columns`. `apr.coordinates` is `1-inclusive` or
`0-half-open`. An explicit class filter is allowed; excluded rows are audited.
Duplicate selected intervals fail rather than silently multiplying tests.

## Residue metrics

Each structure's `metrics_dir/residues.tsv` contains one row per observed
target-chain/reference-position. Omitted positions remain absent on the full
reference axis. Required fields are:

| Meaning | Default column | Required content |
|---|---|---|
| Chain | `chain` | Unique chain name within this target table |
| Reference position | `uniprot_pos` | Finite integer, 1-based; the historical name also accepts non-UniProt references |
| Residue identity | `aa` | Exact one-letter identity in the reference |
| Quality | `eligible` | Explicit true/false or 1/0; blank/NA is rejected |
| Monomer RSA | `rsa_monomer` or `mono_protein_rsa_lr` | Total-residue RSA in the isolated-chain context |
| Assembly RSA | `rsa_assembly`, `assembly_protein_rsa_lr` or `tet_protein_rsa_lr` | Required for `native_context: assembly` |

Override a column using `structures[].columns`, for example:

```json
"columns": {
  "position": "canonical_position",
  "rsa_monomer": "isolated_chain_RSA",
  "rsa_assembly": "complex_RSA"
}
```

Optional scientific keys include `rsa_monomer_ligand`, `rsa_assembly_ligand`,
`delta_sasa_assembly`, `delta_rsa_assembly`, `delta_sasa_ligand`,
`delta_sasa_ligand_monomer`, intra/inter contact-residue counts and backbone
H-bond-proxy counts, `bb_saturation_monomer`, `bb_saturation_assembly`, and
`ca_x/ca_y/ca_z`. All accepted aliases are centralized in `io.METRICS`.
SASA units are Å²; coordinates and Rg use Å; RSA is a fraction, not percent.
Missing optional values become NA, not zero. Explicitly set
`ligand_context_available: false` when no validated ligand context exists.

The table adapter does not reconstruct physical radii or quality criteria from
an RSA column. External producers must document their atom selection,
normalization, solvent probe, assembly construction and eligibility rule.
`status.json` can carry `sequence_sha256`, a successful `status: computed`, and
full measurement provenance. The coordinate backend writes these fields.

`expected_chains` counts copies of the **target reference** in the table.
`native_context` is independently `monomer` or `assembly`, so a single target
chain can be measured in a larger externally prepared complex. Secondary
structure can be mapped with `columns.secondary_structure`; absent DSSP is NA.

## Optional interaction tables

- `contacts.tsv`: `chain_i`, `pos_i`, `chain_j`, `pos_j`, `kind`, `atom_pairs`,
  `min_distance` and preferably unique `i/j` identifiers. Each unordered residue
  pair should occur once. Positions of target chains use reference numbering.
- `backbone_hbonds.tsv`: donor/acceptor chain and position, `kind`, and proxy
  energy. Directed donor–acceptor records remain directed.
- `ligand_contacts.tsv`: `protein_chain`, `uniprot_pos` (or `position`), ligand
  identity, distance and atom-pair counts.
- `strands.tsv`: `chain`, `start`, `end`, `length`, `context`, `strand_id`,
  `edge_candidate` and optional topological evidence. Do not merge contexts.

These files are optional. An absent table is not interpreted as proof that no
interaction or beta edge exists. Target-chain labels prevent positions on a
different protein in a supplied complex from becoming false target APRs.

## Display coordinates

The viewer currently uses a PDB. Set `coordinate_numbering: canonical` only
when PDB chain/residue IDs match the target table. Otherwise supply
`coordinate_map` with columns:

```text
chain    position    display_chain    display_resi
```

`display_resi` includes any insertion code, for example `42A`. The viewer
preparation checks every mapped C-alpha amino-acid identity against the
reference. Unsupported identifiers and missing mappings fail. No offset is
guessed. The coordinate backend writes canonical-numbered display PDBs.

## Homology

Optional `alignment` is a single aligned FASTA containing exactly the reference
IDs and sequences after removing gaps. It must be a scientifically meaningful
alignment of homologues. Complete-link grouping uses minimum pairwise overlap
on MSA columns, default 0.5 relative to the shorter call. Exact union/intersection
position lists are retained; a gap is never filled by taking min/max bounds.
