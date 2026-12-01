# PyMOL use

`apr-structure run study.json` creates a `pymol/` directory inside the configured
output directory. It contains a separate JSON config, PML launcher and command
example file for every structure with coordinates.

For the supplied GAPDH study, starting in the study root:

```bash
cd results/pymol
/Applications/PyMOL.app/Contents/bin/pymol human_1U8F.pml
```

Other launchers are `yeast_3PYM.pml`, `TDH1_AF.pml`, `TDH2_AF.pml`. Generated PSE
files can also be opened directly. For another protein, the filenames use its
configured structure ID. The commands inside the PML files use a proper
`python` / `python end` block; a bare `python function(...)` line is not used.

Useful commands after opening a launcher:

```pml
scene assembly, recall
select current_APR, APR_01
show sticks, current_APR
zoom current_APR, 8

scene monomer, recall
scene RSA, recall
scene interface, recall
```

`interface` exists for assemblies, not a monomer-only input. `APR_01`, `APR_02`,
etc. follow the native calls for that protein in the JSON. The generated
`<structure>_commands.pml` lists their canonical coordinates, peptide sequences
and confidence classes, so the index is not a biological label shared between
proteins. The exact mapping is in `<structure>.json`, and `<structure>_legend.tsv` records the colour key. Retained cofactors are dark grey so their sticks do not share an APR-window colour.

APR colours distinguish windows and repeat across subunits; they do not encode
experimental certainty. The original `structure` object preserves occupancy
and B/pLDDT. Only the `rsa_display` copy stores RSA in occupancy for colouring:
blue 0, white 0.5, red 1, grey for ineligible residues. Values above 1 remain in
the analytical tables. The interface scene uses red for delta SASA ≥5 Å²;
that colour denotes burial, not an APR call. The isolated-chain scene is an
extracted frozen-coordinate chain, not a relaxed monomer model.

Cartoon appearance is PyMOL's rendering. Quantitative DSSP assignments and
beta-edge evidence come from the TSV tables, not a visual impression. Any
interactive polar-contact drawing should be labelled as a display aid rather
than substituted for the backbone H-bond analysis.

To render all configured structures and refresh the gallery:

```bash
apr-structure render /path/to/study.json --pymol /path/to/pymol
```

The command verifies a fresh completion token for each session; an old PSE does
not hide a failed current rendering. Coordinate mapping is checked before view
generation. Missing residues are not fabricated, and positions with an absent
coordinate are omitted from selections.

`view.chain` chooses the chain used for the monomer/RSA/interface close-up.
`view.width` and `view.height` control image size. Keep these settings in the
study configuration and regenerate views after changing them. Merely editing
a rendering image does not change the numerical measurements.
