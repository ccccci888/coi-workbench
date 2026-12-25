"""Run frozen algorithms once; keep workflow review flags separate from assignments."""
import importlib.metadata

from fishbarcode.baseline import identify
from fishbarcode.data import load_barcodes, save_json
from fishbarcode.policy import apply_policy
from .assets import ROOT
from .inputs import parse_batch, normalized_fasta, sha_bytes
from .evidence import collect_evidence


def feature_row(prediction):
    candidates = prediction["candidates"]
    top = candidates[0] if candidates else None
    runner = candidates[1] if len(candidates) > 1 else None
    length = prediction["query_length"]
    return {"length_bp": length, "top_identity": top["identity_percent"] / 100 if top else 0,
            "top_coverage": top["query_coverage_fraction"] if top else 0,
            "top_bits_per_base": top["bit_score"] / length if top else 0,
            "species_margin": (top["bit_score"] - runner["bit_score"]) / top["bit_score"] if runner else 0,
            "runner_observed": float(runner is not None)}


def decisions_for(prediction, query, assets, models):
    import numpy as np
    rule = apply_policy(prediction, assets.policy["policies"]["tie_guard"])
    answers = {"blast": {**rule, "support_score": None}}
    features = feature_row(prediction)
    for name, bundle in models.items():
        score = float(bundle["model"].predict_proba(np.array([[features[k] for k in bundle["features"]]]))[0, 1])
        reasons = []
        if not prediction["candidates"]:
            reasons.append("no_hit_under_search_settings")
        if len(rule["candidate_species_options"]) > 1:
            reasons.append("cross_species_top_score_tie")
        if score + 1e-9 < bundle["threshold"]:
            reasons.append("model_support_below_threshold")
        answers[name] = {"status": "review_required" if reasons else "species_assigned",
                         "assigned_species": None if reasons else prediction["candidates"][0]["species"],
                         "support_score": score, "threshold": bundle["threshold"], "reasons": reasons}
    lower, upper = assets.policy["evaluated_query_length_bp"]
    extra = []
    if not lower <= len(query.sequence) <= upper:
        extra.append("query_length_outside_development_evaluated_range")
    if query.metadata()["ambiguity_fraction"] > .01:
        extra.append("ambiguity_outside_reference_scope")
    for answer in answers.values():
        answer["reasons"] = answer["reasons"] + extra
        if extra:
            answer.update(status="review_required", assigned_species=None)
    return answers, features


class Engine:
    def __init__(self, assets, work):
        self.assets, self.work = assets, work

    def __call__(self, job, directory, progress):
        progress("preparing")
        assets = self.assets
        assets.validate()
        if job["snapshot_sha256"] != assets.manifest_hash:
            raise ValueError("任务资源版本与当前版本不一致。")
        queries = parse_batch(job["fasta_text"])
        directory.mkdir(parents=True, exist_ok=True)
        (directory / "input.fasta").write_text(job["fasta_text"], encoding="utf-8", newline="\n")
        normalized = normalized_fasta(queries)
        (directory / "normalized.fasta").write_text(normalized, encoding="ascii", newline="\n")
        reference, database = assets.prepare(self.work)
        models = assets.load_models()
        progress("searching")
        search_options = assets.manifest.get("search", {})
        search = identify(directory / "normalized.fasta", reference, database, directory / "search", ROOT / "tools/blast/bin",
                          threads=4 if search_options else 2, **search_options)
        progress("scoring")
        evidence = collect_evidence(directory / "search/hits.tsv", search["predictions"], queries, load_barcodes(reference))
        rows = []
        for query, prediction in zip(queries, search["predictions"], strict=True):
            answers, features = decisions_for(prediction, query, assets, models)
            primary = answers[job["method"]]
            flags = list(primary["reasons"])
            if len({a["assigned_species"] for a in answers.values()}) > 1:
                flags.append("engine_disagreement")
            if query.source_label and primary["assigned_species"] and query.source_label != primary["assigned_species"]:
                flags.append("source_label_conflict")
            sites = evidence[query.key]
            if (len(prediction["candidates"]) >= 2 and not sites["diagnostic_count"]
                    and (sites["comparable_positions"] or not search_options)):
                flags.append("no_observed_diagnostic_sites")
            rows.append({**query.metadata(), "prediction": prediction, "methods": answers, "features": features,
                         "evidence": sites, "flags": sorted(set(flags)),
                         "workflow_status": "needs_review" if flags else "ready"})
        manifest = {"schema_version": 1, "run_id": job["id"], "method": job["method"], "snapshot_sha256": assets.manifest_hash,
                    "input_sha256": sha_bytes(job["fasta_text"].encode("utf-8")),
                    "normalized_sha256": sha_bytes(normalized.encode("ascii")), "asset_manifest": assets.manifest,
                    "versions": {k: importlib.metadata.version(k) for k in ["fishbarcode", "numpy", "scikit-learn", "joblib", "fastapi"]},
                    "search": search["run"], "replay_of": job.get("replay_of"),
                    "scope": "Compatible fish COI only. Support scores are not calibrated correctness probabilities. Review flags do not prove novelty."}
        result = {"manifest": manifest, "queries": rows,
                  "summary": {"total": len(rows), "assigned": sum(r["methods"][job["method"]]["assigned_species"] is not None for r in rows),
                              "needs_review": sum(r["workflow_status"] == "needs_review" for r in rows)}}
        save_json(directory / "result.json", result)
        return result
