"""Check reference difference sites against the frozen external COI examples."""
import json
from pathlib import Path

from fishbarcode.data import read_fasta
from fishbarcode.workbench.assets import Assets, ROOT
from fishbarcode.workbench.comparison import align_bases, compare_species, make_aligner, reference_groups


PAIRS = (("Salmo salar", "Oncorhynchus mykiss"), ("Thunnus albacares", "Thunnus obesus"))


def validate():
    library = Assets(ROOT / "app_assets/coi-expanded-v1")
    groups = reference_groups(library.directory)
    samples = read_fasta(ROOT / "data/examples/coi-comparison-external.fasta")
    aligner = make_aligner()
    comparisons = []
    for left, right in PAIRS:
        result = compare_species(groups, left, right)
        anchor = result["anchor"]
        sequence = groups[anchor["species"]][anchor["id"]]
        observations = []
        for sample in samples:
            species = sample.description.split(maxsplit=1)[1]
            if species not in (left, right):
                continue
            expected = "left" if species == left else "right"
            projected = align_bases(aligner, sequence, sample.seq)
            disagreements, missing = [], []
            for site in result["sites"]:
                position = site["position"]
                base = projected.get(position)
                if base is None:
                    missing.append(position)
                elif base != site[expected]:
                    disagreements.append({"position": position, "reference": site[expected], "external": base})
            observations.append({
                "accession": sample.id, "species": species, "uncovered_positions": missing,
                "disagreements": disagreements,
                "matching_sites": result["diagnostic_count"] - len(disagreements) - len(missing),
            })
        comparisons.append({"left": left, "right": right, "anchor": anchor["id"],
                            "diagnostic_count": result["diagnostic_count"], "observations": observations})
    return {"reference_version": library.manifest["id"], "snapshot_sha256": library.manifest_hash,
            "comparisons": comparisons}


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="Write JSON to this path")
    args = parser.parse_args()
    output = json.dumps(validate(), ensure_ascii=True, indent=2) + "\n"
    if args.output:
        args.output.write_text(output, encoding="utf-8")
    else:
        print(output, end="")
