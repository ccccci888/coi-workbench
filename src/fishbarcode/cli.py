"""Command-line entry points for the first project milestone."""
import argparse
import json
from pathlib import Path

from .baseline import build_database, identify, smoke
from .data import audit_dataset
from .split import make_splits
from .benchmark import prepare_benchmark, search_benchmark


def main() -> None:
    parser = argparse.ArgumentParser(prog="fishbarcode")
    sub = parser.add_subparsers(dest="command", required=True)
    audit = sub.add_parser("audit", help="Join source records, validate and quarantine conflicts")
    audit.add_argument("--fasta", type=Path, default=Path("data/raw/DS-AUSDDP_COIsequences_Process_SampleID.fas"))
    audit.add_argument("--specimens", type=Path, default=Path("data/raw/DS-AUSDDP_specimen_sheets.xlsx"))
    audit.add_argument("--output", type=Path, default=Path("data/processed"))
    split = sub.add_parser("split", help="Create group-disjoint, deterministic partitions")
    split.add_argument("--source", type=Path, default=Path("data/processed"))
    split.add_argument("--output", type=Path, default=Path("data/splits"))
    split.add_argument("--seed", type=int, default=20261206)
    split.add_argument("--known-species", type=int, default=80)
    split.add_argument("--unknown-dev-species", type=int, default=10)
    split.add_argument("--unknown-test-species", type=int, default=10)
    split.add_argument("--max-groups", type=int, default=8)
    prepare = sub.add_parser("stage2-prepare", help="Freeze development stress queries and inner folds")
    prepare.add_argument("--splits", type=Path, default=Path("data/splits"))
    prepare.add_argument("--protocol", type=Path, default=Path("configs/stage2_protocol.json"))
    prepare.add_argument("--output", type=Path, default=Path("artifacts/stage2/benchmark"))
    search = sub.add_parser("stage2-search", help="Search the frozen development stress queries")
    search.add_argument("--benchmark", type=Path, default=Path("artifacts/stage2/benchmark"))
    search.add_argument("--reference", type=Path, default=Path("data/splits/reference"))
    search.add_argument("--database", type=Path, default=Path("data/blastdb/reference"))
    search.add_argument("--output", type=Path, default=Path("artifacts/stage2/search"))
    search.add_argument("--tool-dir", type=Path)
    search.add_argument("--threads", type=int, default=2)
    analyze = sub.add_parser("stage2-analyze", help="Fit on calibration species, compare on internal validation")
    analyze.add_argument("--benchmark", type=Path, default=Path("artifacts/stage2/benchmark"))
    analyze.add_argument("--search", type=Path, default=Path("artifacts/stage2/search"))
    analyze.add_argument("--output", type=Path, default=Path("artifacts/stage2/analysis"))
    hard = sub.add_parser("stage3-prepare", help="Build calibration-only species-masked near-relative cases")
    hard.add_argument("--benchmark", type=Path, default=Path("artifacts/stage2/benchmark"))
    hard.add_argument("--search", type=Path, default=Path("artifacts/stage2/search"))
    hard.add_argument("--reference", type=Path, default=Path("data/splits/reference"))
    hard.add_argument("--protocol", type=Path, default=Path("configs/stage3_protocol.json"))
    hard.add_argument("--output", type=Path, default=Path("artifacts/stage3/cases"))
    hard_analyze = sub.add_parser("stage3-analyze", help="Fit hard-case rules and run a disclosed exploratory replay")
    hard_analyze.add_argument("--cases", type=Path, default=Path("artifacts/stage3/cases"))
    hard_analyze.add_argument("--stage2-policy", type=Path, default=Path("reports/stage2_policies.json"))
    hard_analyze.add_argument("--output", type=Path, default=Path("artifacts/stage3/analysis"))
    policy = sub.add_parser("apply-policy", help="Apply a frozen experimental decision policy to BLAST output")
    policy.add_argument("--search", type=Path, required=True)
    policy.add_argument("--policy", type=Path, default=Path("reports/stage2_policies.json"))
    policy.add_argument("--method", choices=["top1", "fixed", "evidence", "length_aware", "stage2_fixed", "tie_guard", "hard_fixed", "hard_evidence"], help="Defaults to the saved package default, or fixed for older packages")
    policy.add_argument("--output", type=Path, default=Path("artifacts/policy_decisions.json"))
    for name in ["build-db", "identify", "smoke"]:
        command = sub.add_parser(name)
        command.add_argument("--tool-dir", type=Path)
        command.add_argument("--database", type=Path, default=Path("data/blastdb/reference"))
        if name in {"build-db", "identify"}:
            command.add_argument("--reference", type=Path, default=Path("data/splits/reference"))
        if name == "identify":
            command.add_argument("--query", type=Path, required=True)
            command.add_argument("--output", type=Path, default=Path("artifacts/query"))
            command.add_argument("--threads", type=int, default=2)
        if name == "smoke":
            command.add_argument("--splits", type=Path, default=Path("data/splits"))
            command.add_argument("--output", type=Path, default=Path("artifacts/baseline_dev"))
    args = parser.parse_args()
    try:
        if args.command == "audit":
            result = audit_dataset(args.fasta, args.specimens, args.output)
        elif args.command == "split":
            result = make_splits(args.source, args.output, seed=args.seed, known_species=args.known_species,
                                 unknown_dev_species=args.unknown_dev_species,
                                 unknown_test_species=args.unknown_test_species, max_groups_per_species=args.max_groups)
        elif args.command == "build-db":
            result = build_database(args.reference, args.database, args.tool_dir)
        elif args.command == "identify":
            result = identify(args.query, args.reference, args.database, args.output, args.tool_dir, args.threads)
        elif args.command == "stage2-prepare":
            result = prepare_benchmark(args.splits, args.protocol, args.output)
        elif args.command == "stage2-search":
            result = search_benchmark(args.benchmark, args.reference, args.database, args.output, args.tool_dir, args.threads)
        elif args.command == "stage2-analyze":
            from .experiment import analyze_experiment
            result = analyze_experiment(args.benchmark, args.search, args.output)
        elif args.command == "stage3-prepare":
            from .hardcases import prepare_hardcases
            result = prepare_hardcases(args.benchmark, args.search, args.reference, args.protocol, args.output)
        elif args.command == "stage3-analyze":
            from .hardcases import analyze_hardcases
            result = analyze_hardcases(args.cases, args.stage2_policy, args.output)
        elif args.command == "apply-policy":
            from .policy import apply_saved_policy
            result = apply_saved_policy(args.search, args.policy, args.method, args.output)
        else:
            result = smoke(args.splits, args.database, args.output, args.tool_dir)
    except (ValueError, OSError, RuntimeError) as error:
        parser.exit(1, f"Error: {error}\n")
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
