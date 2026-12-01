"""Synthetic geometries validate the optional backend, not biological hypotheses."""

import importlib.util
import json
import math
from pathlib import Path
import tempfile
import unittest


HAS_BACKEND = all(importlib.util.find_spec(x) for x in ["freesasa", "Bio", "scipy"])


def synthetic_cif(path, chains=2):
    fields = [
        "group_PDB",
        "id",
        "type_symbol",
        "label_atom_id",
        "label_alt_id",
        "label_comp_id",
        "label_asym_id",
        "label_entity_id",
        "label_seq_id",
        "pdbx_PDB_ins_code",
        "Cartn_x",
        "Cartn_y",
        "Cartn_z",
        "occupancy",
        "B_iso_or_equiv",
        "auth_seq_id",
        "auth_asym_id",
        "pdbx_PDB_model_num",
    ]
    lines = [
        "data_synthetic",
        "loop_",
        "_entity_poly.entity_id",
        "_entity_poly.type",
        "_entity_poly.pdbx_seq_one_letter_code_can",
        "1 'polypeptide(L)' AAA",
        "#",
        "loop_",
    ]
    lines += ["_atom_site." + x for x in fields]
    serial = 0
    for chain in range(chains):
        for position in range(1, 4):
            for name, element, dx, dy in [
                ("N", "N", 0, 0),
                ("CA", "C", 1.3, 0),
                ("C", "C", 2.6, 0),
                ("O", "O", 2.8, 1.1),
                ("CB", "C", 1.3, -1.5),
            ]:
                serial += 1
                lines.append(
                    f"ATOM {serial} {element} {name} . ALA {chr(65 + chain)} 1 {position} ? {(position - 1) * 3.8 + dx} {chain * 5.5 + dy} 0 1 20 {position} {chr(65 + chain)} 1"
                )
    serial += 1
    lines.append(f"HETATM {serial} C C1 . GOL L 2 . ? 1.3 -4.0 0 1 20 500 Z 1")
    lines.append("#")
    path.write_text("\n".join(lines) + "\n")


@unittest.skipUnless(HAS_BACKEND, "optional measure dependencies not installed")
class Geometry(unittest.TestCase):
    def parameters(self):
        return dict(
            quality=dict(minimum_occupancy=0.95, minimum_plddt=70),
            sasa=dict(
                probe_radius=1.4, sr_points=200, lr_slices=100, keep_ligands=["GOL"]
            ),
            contacts=dict(
                cutoff_angstrom=5.0, exclude_same_chain_sequence_separation_le=2
            ),
        )

    def test_isolated_sphere_both_algorithms(self):
        from apr_structure.geometry import sasa

        atom = dict(xyz=[0, 0, 0], radius=1.7)
        expected = 4 * math.pi * (1.7 + 1.4) ** 2
        for algorithm in ["lr", "sr"]:
            self.assertAlmostEqual(
                sasa([atom], [0], self.parameters(), algorithm)[0], expected, places=5
            )

    def test_overlapping_spheres_analytic(self):
        from apr_structure.geometry import sasa

        params = self.parameters()
        params["sasa"]["sr_points"] = 10000
        atoms = [dict(xyz=[0, 0, 0], radius=1.7), dict(xyz=[3.1, 0, 0], radius=1.7)]
        expected = 6 * math.pi * 3.1**2
        self.assertAlmostEqual(
            sum(sasa(atoms, [0, 1], params, "sr").values()), expected, delta=0.2
        )

    def test_new_protein_dimer_and_non_NAD_ligand(self):
        from apr_structure.coordinate_engine import analyze
        from apr_structure.measurement import enrich

        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            source = root / "source.cif"
            synthetic_cif(source)
            spec = dict(
                id="synthetic_dimer",
                protein="unrelated_enzyme",
                source="experimental",
                expected_chains=2,
                file=str(source),
                role="test",
            )
            out = root / "measured"
            analyze(spec, self.parameters(), None, "AAA", out)
            enrich(spec, self.parameters(), "AAA", out)
            status = json.loads((out / "status.json").read_text())
            self.assertEqual(len(status["chains"]), 2)
            self.assertEqual(status["retained_ligands"][0]["resname"], "GOL")
            self.assertTrue((out / "assembly_ligand.pdb").exists())
            self.assertNotIn("tet_NAD.pdb", [p.name for p in out.iterdir()])
            self.assertEqual(status["dssp"]["assembly"]["status"], "not_run")

    def test_noncanonical_polymer_rejected(self):
        from apr_structure.geometry import sequence_map

        with self.assertRaises(ValueError):
            sequence_map("AAA", "HAAA")

    def test_full_polymer_missing_coordinate_mapping(self):
        from apr_structure.geometry import sequence_map

        self.assertEqual(sequence_map("MACK", "ACK"), {1: 2, 2: 3, 3: 4})


if __name__ == "__main__":
    unittest.main()
