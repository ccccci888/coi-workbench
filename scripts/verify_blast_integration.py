"""Exercise real BLAST on a development query, reverse-complement fragment and negative control."""
from pathlib import Path
import random

from Bio.Seq import Seq

from fishbarcode.baseline import identify
from fishbarcode.data import load_barcodes, save_json

root = Path("artifacts/integration_check")
root.mkdir(parents=True, exist_ok=True)
example = load_barcodes(Path("data/splits/dev_known"))[0]
rng = random.Random(20261206)
negative = "".join(rng.choice("ACGT") for _ in range(200))
queries = root / "queries.fasta"
queries.write_text(f">real_development_query\n{example.sequence}\n"
                   f">reverse_complement_200bp\n{Seq(example.sequence[100:300]).reverse_complement()}\n"
                   f">synthetic_random_negative_control\n{negative}\n", encoding="ascii")
result = identify(queries, Path("data/splits/reference"), Path("data/blastdb/reference"), root / "results")
predictions = {row["query_id"]: row for row in result["predictions"]}
checks = {
    "real_query_expected_species": predictions["real_development_query"]["predicted_species"] == example.species,
    "reverse_fragment_expected_species": predictions["reverse_complement_200bp"]["predicted_species"] == example.species,
    "reverse_fragment_negative_strand": predictions["reverse_complement_200bp"]["candidates"][0]["strand"] == "-",
    "synthetic_random_has_no_hit_under_current_parameters": predictions["synthetic_random_negative_control"]["status"] == "no_hit",
}
save_json(Path("reports/blast_integration_check.json"), {
    "checks": checks, "expected_development_species": example.species,
    "development_source_id": example.process_id,
    "notes": ["Only the first query is a full real development specimen.",
              "The reverse fragment is derived from that development specimen; the negative control is synthetic.",
              "These are engineering checks, not a short-fragment accuracy estimate or an external validation."],
})
if not all(checks.values()):
    raise SystemExit(f"Integration check failed: {checks}")
print(checks)
