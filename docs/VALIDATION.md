# Validation of version 0.1.0

The development checks distinguish completed calculations from interface tests.

- 25 unit/contract tests passed, including bad sequence and numbering rejection,
  explicit zero-based import, audited class filtering, duplicate rejection,
  missing-value propagation, two-chain averaging, a single target in an assembly
  context, exact-shift p-value resolution, composition-preserving draws, BH,
  rare-amino-acid handling and noncontiguous homologous projections.
- Optional coordinate tests passed for analytic SASA geometries and a synthetic
  three-residue non-GAPDH dimer with a GOL ligand. Synthetic data are only tests.
- A real TDH2 AlphaFold mmCIF was reprocessed with the generalized backend.
  All 332 monomer LR/SR SASA and RSA values matched the previous calculation
  exactly; DSSP assignments and contact-pair counts also matched.
- The actual 20-call GAPDH dataset passed full prediction/reference/peptide
  validation and completed numerical analysis with explicit unavailable tests.
- PyMOL rendering produced four sessions and 14 images. The human tetramer APR
  image and a TDH3 accessibility profile were visually inspected.
- The package built successfully as a wheel without modifying installed packages.
  Python static checks passed. Fresh environment installation on another OS
  was not tested.

The table workflow used Python 3.13, numpy 2.5.2, pandas 3.0.5, PyYAML 6.0.3 and
matplotlib 3.11.1. Coordinate regression used the existing Python 3.14.7
`apr_burial` environment with FreeSASA 2.2.1, BioPython 1.88, numpy 2.3.5,
scipy 1.18.1 and DSSP 4.5.3. PyMOL used the installed Mac application. Exact
versions and source hashes are recorded in the study manifests and render logs.

These checks validate specified computational behaviours, not the biological
truth of an APR prediction, an experimental oligomeric equilibrium, or the
chemical accuracy of the backbone H-bond proxy. The beta-edge heuristic has
not undergone an independent large benchmark. External tables still require
valid provenance and correctly defined structural contexts.
