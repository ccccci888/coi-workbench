from pathlib import Path
import tempfile
import unittest

from fishbarcode.baseline import digest, identify, parse_hits, rank_species
from fishbarcode.data import Barcode, save_json, sequence_group, write_barcodes


class BaselineTests(unittest.TestCase):
    def test_invalid_and_duplicated_queries_rejected_before_search(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            query = root / "query.fasta"
            for content in [">q\nATGZ\n", ">q\nNNNN\n", ">q\nATGC\n>q\nATGA\n"]:
                query.write_text(content, encoding="ascii")
                with self.assertRaises(ValueError):
                    identify(query, root / "unused_ref", root / "unused_db", root / "out")

    def test_changed_database_bytes_rejected_before_search(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            reference = root / "ref"
            row = Barcode("r", "s", "Alpha one", "Alpha", "ATGC", sequence_group("ATGC"), 4, 0, 0)
            write_barcodes(reference, [row])
            query = root / "q.fasta"
            query.write_text(">q\nATGC\n", encoding="ascii")
            index = root / "reference.nhr"
            index.write_bytes(b"original database")
            save_json(root / "reference.build.json", {
                "reference_sha256": digest(reference / "sequences.fasta"),
                "reference_metadata_sha256": digest(reference / "metadata.tsv"),
                "database_files": [{"filename": index.name, "sha256": digest(index)}],
            })
            index.write_bytes(b"changed database")
            with self.assertRaisesRegex(ValueError, "Database file missing or changed"):
                identify(query, reference, root / "reference", root / "out")

    def test_candidates_are_distinct_species_not_record_votes(self):
        hits = [dict(species=species, bit_score=score, query_coverage_fraction=1.0,
                     identity_percent=100, reference_id=identifier)
                for species, score, identifier in [("Alpha one", 100, "a"), ("Alpha one", 99, "b"),
                                                   ("Beta two", 98, "c")]]
        ranked = rank_species(hits)
        self.assertEqual([row["species"] for row in ranked], ["Alpha one", "Beta two"])
        self.assertEqual(ranked[1]["bit_score"], 98)

    def test_reverse_strand_coverage_uses_query_coordinates(self):
        reference = Barcode("r", "s", "Alpha one", "Alpha", "ATGC", sequence_group("ATGC"), 4, 0, 0)
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "hits.tsv"
            path.write_text("q\tlcl|r\t98\t90\t1\t0\t6\t95\t100\t11\t1e-20\t120\t100\t110\tATGC\tATGC\n", encoding="ascii")
            hit = parse_hits(path, {"r": reference})["q"][0]
            self.assertEqual(hit["strand"], "-")
            self.assertAlmostEqual(hit["query_coverage_fraction"], 0.9)


if __name__ == "__main__":
    unittest.main()
