# Scientific methods and limits

## Sequence mapping and coordinate preparation

APR import requires exact full prediction/reference sequence equality and exact
peptide agreement at the declared coordinates. Class, tools, original row,
source hash and sequence hash are retained. Imported calls are predictions;
MSA projections are measurement windows with a separate `called_here` field.

The optional coordinate backend maps the full mmCIF polymer sequence to the
reference before mapping observed atoms. It rejects ambiguous alignments,
unmatched tags, mutations and nonstandard residue chemistry. Missing coordinate
positions therefore do not create a spurious numbering shift. One alternative
conformer is selected per residue by mean occupancy, with deterministic ties;
zero-occupancy atoms, H/D and water are excluded. Eligibility requires complete
standard heavy atoms and the occupancy cutoff; AlphaFold inputs additionally
use their explicitly declared pLDDT cutoff. Crystallographic B is not treated
as pLDDT. Neighbour-incompleteness and sequence-gap flags are reported separately.

## SASA, RSA and interfaces

The default backend uses a 1.4 Å probe, FreeSASA Lee–Richards with 100 slices,
and an independent Fibonacci-sphere SR calculation with 2000 points. Protein
radii come from FreeSASA's default ProtOr classifier. Retained ligand element
radii are C 1.70, N 1.55, O 1.52, P/S 1.80 Å; unsupported elements fail rather
than receiving guessed radii. The two algorithms are tested against analytic
single and overlapping spheres. The independent SR engine follows the earlier
GAPDH protocol because the installed FreeSASA SR branch failed its isolated-
sphere control; that observation is not a claim that every FreeSASA build is
affected. [FreeSASA API documentation](https://freesasa.github.io/python/classes.html).

RSA is total-residue SASA divided by the Tien theoretical maximum for that
residue type. Raw side-chain SASA is retained separately and is not divided by
a total-residue maximum under the name “side-chain RSA”. Values above 1 remain
in tables; only the display colour saturates at 1.
[Tien et al., 2013](https://doi.org/10.1371/journal.pone.0080635).

Compare isolated chains, chains with retained local ligand, the supplied
protein assembly, and the same assembly with retained ligands, all at fixed
coordinates. Each ligand is assigned to its nearest protein chain for the
isolated-chain context; ligand ownership and distances are logged. The
assembly ligand context retains all selected ligands. Pairwise interface
tables contain total surface loss and half-loss. Summed pairwise losses need
not equal the multimer's total loss because occlusion can overlap.

These quantities are geometric occlusion, not ligand-binding energy,
thermodynamic stabilization, a relaxed monomer or a simulated apo transition.
The user must supply the intended biological assembly. Missing atoms can
affect neighbouring SASA even when the measured residue itself is complete.

## Contacts, H-bonds and beta edges

Default contacts use heavy-atom distance ≤5 Å; intra-chain neighbours separated
by at most two reference positions are excluded. Unique residue pairs and
atom-pair counts are distinct quantities. Ligand distances denote proximity.

Backbone H-bonds use a Kabsch–Sander-style electrostatic proxy with a reconstructed
backbone H, excluding Pro donors and peptide breaks. The energy cutoff is
−0.5 kcal/mol in that proxy; water, protonation states and side-chain chemistry
are not modelled. Donor/acceptor availability and site-saturation fractions
are separate from bond counts.

DSSP output is parsed with explicit amino-acid and residue-ID verification.
An unavailable executable, a failed command and missing annotations are
recorded rather than replaced by coil or another secondary-structure method.
The earlier GAPDH tetramer outputs lack a few chain-start DSSP records; those
remain missing in the supplied snapshot.

An edge candidate is an E run of at least four residues with at least half of
its interior residues contacting one partner strand according to DSSP BP1/BP2.
This is a topological heuristic requiring inspection of exposure, caps, both
sheet faces and uncertainty. It is not an amyloid-core label.

## APR measurements and units of inference

A position enters the structure-average profile only if present and eligible
in every configured target chain. Each position is averaged over chains before
any null test. Partial-window descriptive means are explicitly labelled and
are distinct from complete-window estimates. Per-chain tables are diagnostics,
not independent replicates. Within-chain Rg is computed in each chain's own
coordinate frame; subunit coordinates are never averaged to make a fictitious
point cloud. Experimental and predicted structures are separated in testing.

## Statistical nulls

The default primary metric is within-amino-acid standardized native-context RSA:
z = (RSA − mean for that amino acid) / sample SD for that amino acid, calculated
on the chain-average profile. At least five eligible residues of that type and
nonzero variance are required. Rare types remain missing. An explicit
`statistics.primary: RSA` alternative is available for a prospectively chosen
design; it must not be selected after inspecting p-values.

Exact shifts enumerate each possible circular translation on the full reference
axis. A translated individual window cannot cross a sequence terminus, the
union size must remain unchanged, and all tested positions must be finite.
Duplicate masks are removed. The observed mask is included. The lower-tail p is
the fraction of valid masks with mean ≤ observed; resolution is 1/N_valid,
not 1/100000 for a protein with only a few hundred possible shifts. This null
conditions on the valid placements and quality mask; it is not a biochemical
generative model of aggregation. Degenerate or small null spaces limit inference.

Composition sampling draws exact amino-acid counts without replacement from
eligible positions, using a stable label-derived seed and the configured draw
count (default 10000). Its p uses the plus-one Monte Carlo correction. It does
not preserve contiguous blocks or local context, so it remains a sensitivity
analysis. Raw-RSA shift tests are diagnostic when standardized RSA is primary.

BH correction separates experimental/predicted structures and global/window
families, and separates primary tests from exploratory composition tests.
Tests with unavailable metrics produce no p/q. Changing windows, structures,
tiers or thresholds creates additional analytical choices not automatically
accounted for by this correction. Homologues and multiple conformations are
not assumed to be independent experimental samples.

Matched-block composition/domain nulls, explicit interface-enrichment tests,
MD, modification-specific chemistry and aggregation experiments are not
implemented by this release. An available low RSA or an unavailable p-value
must not be turned into evidence for or against amyloid formation.
