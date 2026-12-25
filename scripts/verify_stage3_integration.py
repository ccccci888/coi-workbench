"""Check the saved ambiguity example through real BLAST and the runtime policy interface."""
from pathlib import Path

from fishbarcode.baseline import identify
from fishbarcode.data import save_json
from fishbarcode.policy import apply_saved_policy

output = Path("artifacts/stage3/ambiguity_demo")
identify(Path("data/examples/ambiguous_query.fasta"), Path("data/splits/reference"),
         Path("data/blastdb/reference"), output)
result = apply_saved_policy(output, Path("reports/stage3_policies.json"), "tie_guard", output / "decisions.json")
decision = result["decisions"][0]
checks = {
    "no_species_assignment_on_tie": decision["assigned_species"] is None,
    "explicit_review_status": decision["status"] == "review_required",
    "explicit_tie_reason": "cross_species_top_score_tie" in decision["reasons"],
    "both_candidate_species_preserved": set(decision["candidate_species_options"]) == {"Squalus albifrons", "Squalus edmundsi"},
    "shared_genus_is_evidence_only": decision["shared_candidate_genus"] == "Squalus" and decision["genus_evidence_only"] is True and "assigned_genus" not in decision,
}
save_json(Path("reports/stage3_integration.json"), {"checks": checks, "decision": decision,
          "scope": "Real BLAST on a previously inspected development fragment; runtime engineering check only, not independent validation."})
if not all(checks.values()):
    raise SystemExit(f"Stage-three integration failed: {checks}")
print(checks)
