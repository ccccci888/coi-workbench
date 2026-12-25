"""Observed reference differences on the query's own coordinate system."""
from collections import defaultdict

from fishbarcode.baseline import OUT_FIELDS


def project(hsp):
    start, end = int(hsp["qstart"]), int(hsp["qend"])
    step, position = (1 if end >= start else -1), start
    bases = {}
    for query, subject in zip(hsp["qseq"].upper(), hsp["sseq"].upper(), strict=True):
        if query == "-":
            continue
        if subject in "ACGT":
            bases[position] = subject if step == 1 else subject.translate(str.maketrans("ACGT", "TGCA"))
        position += step
    if position != end + step:
        raise ValueError("比对坐标与序列长度不一致。")
    return bases


def observed_sites(sequence, top_maps, runner_maps):
    result = {"comparable_positions": 0, "comparable_fraction": 0.0, "diagnostic_count": 0, "sites": [],
              "scope": "仅描述当前前两候选参考组的已观察差异，不证明真实物种身份，也不能排除库外近缘种。"}
    if not top_maps or not runner_maps or any(x is None for x in [*top_maps, *runner_maps]):
        return result
    query = {i+1: base for i, base in enumerate(sequence) if base in "ACGT"}
    common = set(query).intersection(*(x.keys() for x in [*top_maps, *runner_maps]))
    sites = []
    for i in sorted(common):
        a, b = {m[i] for m in top_maps}, {m[i] for m in runner_maps}
        if len(a) == len(b) == 1 and a != b:
            x, y = next(iter(a)), next(iter(b))
            sites.append({"position": i, "query": query[i], "top": x, "runner": y,
                          "supports": "top" if query[i] == x else "runner" if query[i] == y else "neither"})
    return {**result, "comparable_positions": len(common), "comparable_fraction": len(common) / len(sequence),
            "diagnostic_count": len(sites), "sites": sites}


def collect_evidence(hits_path, predictions, queries, references):
    by_species = defaultdict(list)
    for ref in references:
        by_species[ref.species].append(ref.process_id)
    needed = {p["query_id"]: {ref for hit in p["candidates"][:2] for ref in by_species[hit["species"]]} for p in predictions}
    maps = {}
    with hits_path.open(encoding="utf-8") as handle:
        for line in handle:
            early = line.split("\t", 2)
            identifier, subject = early[0], early[1].removeprefix("lcl|")
            if subject in needed.get(identifier, ()):
                maps[(identifier, subject)] = project(dict(zip(OUT_FIELDS, line.rstrip("\n").split("\t"), strict=True)))
    sequence = {q.key: q.sequence for q in queries}
    output = {}
    for prediction in predictions:
        identifier = prediction["query_id"]
        groups = [[maps.get((identifier, ref)) for ref in by_species[hit["species"]]] for hit in prediction["candidates"][:2]]
        groups += [[]] * (2 - len(groups))
        output[identifier] = observed_sites(sequence[identifier], groups[0], groups[1])
    return output
