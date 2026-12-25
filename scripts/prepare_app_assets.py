"""Bundle the small public reference snapshot and trusted, locally trained model weights."""
from pathlib import Path
import json
import shutil

from Bio import SeqIO
from fishbarcode.baseline import digest
from fishbarcode.data import save_json

ROOT = Path(__file__).resolve().parents[1]
source = ROOT / "artifacts/reference_coverage"
target = ROOT / "app_assets/coi-r66-v1"
training = json.loads((source / "training_manifest.json").read_text(encoding="utf-8"))
external = json.loads((ROOT / "reports/external_validation_summary.json").read_text(encoding="utf-8"))
target.mkdir(parents=True, exist_ok=True)
mapping = {"reference.fasta": source / "ref4/reference/sequences.fasta", "reference.tsv": source / "ref4/reference/metadata.tsv",
           "policy.json": ROOT / "reports/selected_method_policy.json"}
for key in ["rf_base", "lr_base"]:
    definition = training["models"]["ref4_" + key]
    path = source / "models" / ("ref4_" + key + ".joblib")
    assert digest(path) == definition["model_sha256"]
    mapping[key + ".joblib"] = path
for name, path in mapping.items():
    shutil.copyfile(path, target / name)
models = {key: {"filename": key + ".joblib", **training["models"]["ref4_" + key],
                "native_external": external["native"]["ref4_" + key]} for key in ["rf_base", "lr_base"]}
ids = {"KU885606.1", "FJ165392.1", "KU942786.1"}
selected = json.loads((ROOT / "artifacts/external_validation/accepted_sources.json").read_text(encoding="utf-8"))
examples = [{"id": row["accession"], "source_label": row["source_organism"], "sequence": row["sequence"], "source_url": row["source_url"]}
            for row in selected if row["accession"] in ids]
assert len(examples) == 3
save_json(target / "examples.json", examples)
manifest = {"id": "coi-r66-v1", "title": "鱼类COI验证参考库", "records": 264, "species": 66,
            "dataset": "Marine fishes (from Australia) COI barcode reference library, v3", "doi": "10.25919/8haz-aa91", "license": "CC BY 4.0",
            "attribution": "Appleyard, Ward, Pogonoski, Graham, Last, Deagle & Holmes (2024), CSIRO v3. Subset selection and cleaning by this project.",
            "models": models, "versions": training["versions"], "fitting_cases": 960, "fitting_known_species": 36, "fitting_unknown_species": 30,
            "cv": "3 folds grouped by genus; no masked augmentation", "binary_target": "Accept the highest retrieved species candidate, or require review",
            "native_external_rule": external["native"]["ref4_rule_tuned"],
            "files": {name: digest(target / name) for name in [*mapping, "examples.json"]}}
save_json(target / "manifest.json", manifest)
(target / "README.txt").write_text("Public COI reference subset: " + manifest["attribution"] + "\nhttps://doi.org/10.25919/8haz-aa91\nhttps://creativecommons.org/licenses/by/4.0/\nModel weights were fitted locally; model scores are not calibrated correctness probabilities.\nExamples retain the original source labels; they include a known label/sequence conflict and must not be treated as verified biological identifications.\n", encoding="utf-8")
print(json.dumps({"assets": str(target), "records": 264, "models": list(models), "example_records": len(examples)}, ensure_ascii=False))
