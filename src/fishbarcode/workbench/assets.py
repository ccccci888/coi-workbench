"""Validated, fixed local reference and trusted model assets."""
import json
from pathlib import Path
import shutil

from fishbarcode.baseline import digest, build_database

ROOT = Path(__file__).resolve().parents[3]
METHODS = {"blast": "BLAST · 阈值与并列复核", "rf_base": "随机森林 · 候选核验", "lr_base": "逻辑回归 · 候选核验"}


class Assets:
    def __init__(self, directory=None):
        self.directory = Path(directory or ROOT / "app_assets/coi-r66-v1")
        self.manifest = json.loads((self.directory / "manifest.json").read_text(encoding="utf-8"))
        self.manifest_hash = digest(self.directory / "manifest.json")
        self.validate()
        self.policy = json.loads((self.directory / "policy.json").read_text(encoding="utf-8"))

    def validate(self):
        if digest(self.directory / "manifest.json") != self.manifest_hash:
            raise ValueError("资源清单发生变化，请重启并核验资源。")
        for name, expected in self.manifest["files"].items():
            if Path(name).name != name or digest(self.directory / name) != expected:
                raise ValueError(f"资源校验失败：{name}")

    def prepare(self, work):
        self.validate()
        reference = work / "reference"
        reference.mkdir(parents=True, exist_ok=True)
        for original, target in [("reference.fasta", "sequences.fasta"), ("reference.tsv", "metadata.tsv")]:
            dest = reference / target
            if not dest.exists():
                shutil.copyfile(self.directory / original, dest)
            if digest(dest) != self.manifest["files"][original]:
                raise ValueError("运行参考库已改变，拒绝使用。")
        database = work / "blastdb/reference"
        if not database.with_suffix(".build.json").exists():
            build_database(reference, database, ROOT / "tools/blast/bin")
        return reference, database

    def load_models(self):
        import joblib
        self.validate()  # Never deserialize uploaded or unverified models.
        models = {}
        for key, item in self.manifest["models"].items():
            model = joblib.load(self.directory / item["filename"])
            if (model["features"] != item["features"] or model["threshold"] != item["threshold"]
                    or model["reference_sha256"] != self.manifest["files"]["reference.fasta"]):
                raise ValueError("模型与资源清单不一致。")
            # A fixed reduction order avoids tiny thread-scheduling differences on replay.
            if hasattr(model["model"], "n_jobs"):
                model["model"].set_params(n_jobs=1)
            models[key] = model
        return models
