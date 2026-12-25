from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from Bio.Seq import Seq

from fishbarcode.data import Barcode, audit_dataset, sequence_group, write_barcodes, load_barcodes
from fishbarcode.split import connected_groups, make_splits


def barcode(identifier, species, sequence, sample=None):
    return Barcode(identifier, sample or identifier, species, species.split()[0], sequence,
                   sequence_group(sequence), len(sequence), 0, 0)


class DataPipelineTests(unittest.TestCase):
    def test_reverse_complement_shares_group(self):
        sequence = "ATGCGATTCA"
        self.assertEqual(sequence_group(sequence), sequence_group(str(Seq(sequence).reverse_complement())))

    def test_transitive_specimen_and_sequence_links(self):
        rows = [barcode("a", "Alpha one", "ATGC", "specimen1"),
                barcode("b", "Alpha one", "ATGA", "specimen1"),
                barcode("c", "Alpha one", "TCAT", "specimen2")]
        self.assertEqual(len(connected_groups(rows)), 1)

    def test_conflicting_labels_quarantined_and_reasons_reconcile(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            fasta = root / "raw.fasta"
            fasta.write_text(">a|Alpha one|s1\nATGC--\n>b|Beta two|s2\nGCAT\n"
                             ">c|Alpha sp.|s3\nATGA\n>d|Gamma three|s4\nNNNN\n", encoding="ascii")
            metadata = {i: {"Identification": species, "Sample ID": sample}
                        for i, species, sample in [("a", "Alpha one", "s1"), ("b", "Beta two", "s2"),
                                                   ("c", "Alpha sp.", "s3"), ("d", "Gamma three", "s4")]}
            with patch("fishbarcode.data.read_specimens", return_value=metadata):
                report = audit_dataset(fasta, root / "unused.xlsx", root / "output", min_length=4, max_length=10)
            self.assertEqual(report["accepted_records"], 0)
            self.assertEqual(report["excluded_records"], 4)
            self.assertEqual(report["cross_species_conflicting_sequence_groups"], 1)
            self.assertEqual(report["exclusion_reason_counts"]["cross_species_exact_sequence_conflict"], 2)
            self.assertEqual(report["transformations"]["records_with_alignment_gaps_removed"], 1)

    def test_header_metadata_mismatch_is_not_silently_used(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            fasta = root / "raw.fasta"
            fasta.write_text(">a|Alpha one|s1\nATGC\n", encoding="ascii")
            with patch("fishbarcode.data.read_specimens", return_value={"a": {"Identification": "Beta two", "Sample ID": "s1"}}):
                report = audit_dataset(fasta, root / "unused.xlsx", root / "out", min_length=4, max_length=10)
            self.assertEqual(report["exclusion_reason_counts"]["species_label_mismatch"], 1)

    def test_real_split_is_deterministic_and_group_disjoint(self):
        # Check the actual source-derived subset when it has been generated locally.
        source = Path("data/processed")
        if not (source / "metadata.tsv").exists():
            self.skipTest("Public dataset has not been downloaded")
        with tempfile.TemporaryDirectory() as temporary:
            first, second = Path(temporary) / "first", Path(temporary) / "second"
            report = make_splits(source, first)
            self.assertEqual(report, make_splits(source, second))
            self.assertEqual((first / "membership.tsv").read_bytes(), (second / "membership.tsv").read_bytes())
            partitions = {name: load_barcodes(first / name) for name in report["partitions"]}
            all_groups = [row.sequence_group for rows in partitions.values() for row in rows]
            self.assertEqual(len(all_groups), len(set(all_groups)))
            for name in ["dev_unknown", "test_unknown"]:
                self.assertEqual(report["unknown_species_with_genus_in_reference"][name], 5)
            reference_species = {row.species for row in partitions["reference"]}
            self.assertTrue(reference_species.isdisjoint(row.species for row in partitions["dev_unknown"]))
            self.assertTrue(reference_species.isdisjoint(row.species for row in partitions["test_unknown"]))
            dev_novel = {row.genus for row in partitions["dev_unknown"]} - {row.genus for row in partitions["reference"]}
            test_novel = {row.genus for row in partitions["test_unknown"]} - {row.genus for row in partitions["reference"]}
            self.assertTrue(dev_novel.isdisjoint(test_novel))

    def test_modified_fasta_metadata_id_mismatch_detected(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            write_barcodes(root, [barcode("a", "Alpha one", "ATGC")])
            (root / "sequences.fasta").write_text(">b\nATGC\n", encoding="ascii")
            with self.assertRaises(ValueError):
                load_barcodes(root)


if __name__ == "__main__":
    unittest.main()
