import csv
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
import pandas as pd

from apr_structure.io import import_amyloscope, load_structure, read_fasta, boolean
from apr_structure.statistics import (
    exact_shifts,
    composition_null,
    aa_standardize,
    bh,
    stable_seed,
)
from apr_structure.analysis import profile, measure_window
from apr_structure.homology import group_and_measure


class Contracts(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.cfg = {
            "_base": self.root,
            "apr": {"regions": "calls.tsv", "prediction_config": "prediction.json"},
        }
        self.sequence = "ACDEFGHIKLMNPQRSTVWY"
        (self.root / "prediction.json").write_text(
            json.dumps({"proteins": [{"id": "enzyme", "sequence": self.sequence}]})
        )
        self.write_calls([["enzyme", 2, 4, "CDE", "moderate", 3]])

    def tearDown(self):
        self.tmp.cleanup()

    def write_calls(self, rows):
        with (self.root / "calls.tsv").open("w") as handle:
            w = csv.writer(handle, delimiter="\t")
            w.writerow(["Protein", "Start", "End", "Region", "Class", "Length"])
            w.writerows(rows)

    def test_exact_sequence_and_source_metadata(self):
        calls, _ = import_amyloscope(self.cfg, {"enzyme": self.sequence})
        self.assertEqual(calls[0]["confidence"], "moderate")
        self.assertEqual(calls[0]["sequence"], "CDE")
        self.assertEqual(calls[0]["source_row"], 2)

    def test_wrong_peptide_rejected(self):
        self.write_calls([["enzyme", 3, 5, "CDE", "moderate", 3]])
        with self.assertRaises(ValueError):
            import_amyloscope(self.cfg, {"enzyme": self.sequence})

    def test_wrong_full_prediction_sequence_rejected(self):
        with self.assertRaises(ValueError):
            import_amyloscope(self.cfg, {"enzyme": self.sequence[:-1] + "A"})

    def test_duplicate_intervals_rejected(self):
        self.write_calls([["enzyme", 2, 4, "CDE", "moderate", 3]] * 2)
        with self.assertRaises(ValueError):
            import_amyloscope(self.cfg, {"enzyme": self.sequence})

    def test_zero_based_conversion_is_explicit(self):
        self.write_calls([["enzyme", 1, 4, "CDE", "moderate", 3]])
        self.cfg["apr"]["coordinates"] = "0-half-open"
        calls, _ = import_amyloscope(self.cfg, {"enzyme": self.sequence})
        self.assertEqual((calls[0]["start"], calls[0]["end"]), (2, 4))

    def test_class_filter_has_audit(self):
        self.write_calls(
            [
                ["enzyme", 2, 4, "CDE", "moderate", 3],
                ["enzyme", 5, 6, "FG", "strong", 2],
            ]
        )
        self.cfg["apr"]["classes"] = ["strong"]
        calls, rejected = import_amyloscope(self.cfg, {"enzyme": self.sequence})
        self.assertEqual((len(calls), len(rejected)), (1, 1))
        self.assertEqual(rejected[0]["exclusion_reason"], "explicit_class_filter")

    def test_duplicate_fasta_id_rejected(self):
        p = self.root / "bad.fa"
        p.write_text(">a\nAAA\n>a\nAAA\n")
        with self.assertRaises(ValueError):
            read_fasta(p)

    def test_boolean_missing_not_false(self):
        with self.assertRaises(ValueError):
            boolean("NA")

    def structure(self, missing=False):
        records = []
        for chain, values in [("A", [0.1, 0.2, 0.3]), ("B", [0.3, 0.4, 0.5])]:
            for pos, aa in enumerate("ACD", 1):
                if missing and chain == "B" and pos == 2:
                    continue
                records.append(
                    dict(
                        chain=chain,
                        uniprot_pos=pos,
                        aa=aa,
                        eligible=True,
                        rsa_monomer=values[pos - 1] + 0.1,
                        rsa_assembly=values[pos - 1],
                        ca_x=pos,
                        ca_y=0,
                        ca_z=0,
                    )
                )
        directory = self.root / "metrics"
        directory.mkdir(exist_ok=True)
        pd.DataFrame(records).to_csv(directory / "residues.tsv", sep="\t", index=False)
        return load_structure(
            {"_base": self.root},
            dict(
                id="another_dimer",
                protein="enzyme",
                metrics_dir="metrics",
                expected_chains=2,
                source="experimental",
            ),
            {"enzyme": "ACD"},
        )

    def test_arbitrary_dimer_chain_average(self):
        s = self.structure()
        p = profile(s)
        self.assertAlmostEqual(p.loc[1, "rsa_native"], 0.2)
        self.assertAlmostEqual(
            measure_window(s, [1, 2, 3])["mean_RSA_native_complete"], 0.3
        )

    def test_missing_chain_position_stays_missing(self):
        s = self.structure(missing=True)
        p = profile(s)
        self.assertTrue(np.isnan(p.loc[2, "rsa_native"]))
        row = measure_window(s, [1, 2, 3])
        self.assertEqual(row["eligible_coverage"], 2 / 3)
        self.assertIsNone(row["mean_RSA_native_complete"])

    def test_single_target_chain_can_have_assembly_context(self):
        self.structure()
        path = self.root / "metrics/residues.tsv"
        data = pd.read_csv(path, sep="\t")
        data[data.chain == "A"].to_csv(path, sep="\t", index=False)
        structure = load_structure(
            {"_base": self.root},
            dict(
                id="target_in_complex",
                protein="enzyme",
                metrics_dir="metrics",
                expected_chains=1,
                source="experimental",
                native_context="assembly",
            ),
            {"enzyme": "ACD"},
        )
        self.assertEqual(structure["native_metric"], "rsa_assembly")
        self.assertAlmostEqual(profile(structure).loc[1, "rsa_native"], 0.1)

    def test_noninteger_positions_rejected(self):
        self.structure()
        p = self.root / "metrics/residues.tsv"
        d = pd.read_csv(p, sep="\t")
        d["uniprot_pos"] = d.uniprot_pos.astype(float)
        d.loc[0, "uniprot_pos"] = 1.2
        d.to_csv(p, sep="\t", index=False)
        with self.assertRaises(ValueError):
            load_structure(
                {"_base": self.root},
                dict(
                    id="x",
                    protein="enzyme",
                    metrics_dir="metrics",
                    expected_chains=2,
                    source="experimental",
                ),
                {"enzyme": "ACD"},
            )

    def test_global_mask_overlap_not_double_counted(self):
        result, null = exact_shifts([1, 2, 3, 4], [(1, 2), (2, 3)])
        self.assertEqual(result["observed"], 2)
        self.assertEqual(result["n_unique_valid_masks"], 2)

    def test_exact_p_resolution_and_identity_shift(self):
        result, null = exact_shifts([1, 2, 3, 4], [(1, 1)])
        self.assertEqual(result["p_lower"], 0.25)
        self.assertEqual(result["p_resolution"], 0.25)
        self.assertEqual(len(null), 4)

    def test_missing_values_are_not_zero(self):
        result, null = exact_shifts([np.nan, 2, 3], [(1, 1)])
        self.assertEqual(result["status"], "insufficient_coverage")
        self.assertEqual(null, [])

    def test_composition_null_exact_counts(self):
        result, null = composition_null([1, 2, 100, 200], "AACC", [1, 3], 100, 7)
        self.assertTrue(set(null) <= {50.5, 51.0, 100.5, 101.0})
        self.assertGreater(result["p_lower"], 0)

    def test_random_seed_is_label_stable(self):
        self.assertEqual(stable_seed(42, "a", "b"), stable_seed(42, "a", "b"))
        self.assertNotEqual(stable_seed(42, "a", "b"), stable_seed(42, "b", "a"))

    def test_rare_amino_acids_remain_unstandardized(self):
        z = aa_standardize([1, 2, 3, 4, 5, 6], "AAAAAW", 5)
        self.assertTrue(np.isnan(z[-1]))
        self.assertAlmostEqual(float(z[:5].mean()), 0)

    def test_bh_known_example(self):
        np.testing.assert_allclose(bh([0.01, 0.04, 0.03]), [0.03, 0.04, 0.04])

    def test_group_projection_does_not_become_new_call(self):
        (self.root / "msa.fa").write_text(">one\nACD-EF\n>two\nACDGEF\n")
        cfg = {
            "_base": self.root,
            "alignment": "msa.fa",
            "grouping": {"minimum_overlap": 0.5},
        }
        calls = [dict(protein="one", apr_id="one_2_4", start=2, end=4)]
        out = self.root / "out"
        out.mkdir()
        groups = group_and_measure(
            cfg, {"one": "ACDEF", "two": "ACDGEF"}, calls, [], out
        )
        projected = next(g for g in groups if g["protein"] == "two")
        self.assertFalse(projected["called_here"])
        self.assertEqual(projected["positions"], "2,3,5")
        self.assertFalse(projected["contiguous"])


if __name__ == "__main__":
    unittest.main()
