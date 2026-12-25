"""Score a contiguous COI fragment against two reference groups."""
from fishbarcode.data import read_fasta
from .comparison import make_aligner


MIN_COVERAGE_PERCENT = 90


def orient(aligner, anchor, sequence):
    reverse = sequence.reverse_complement()
    choices = [(sequence, aligner.align(anchor, sequence)), (reverse, aligner.align(anchor, reverse))]
    oriented, alignments = max(choices, key=lambda choice: choice[1].score)
    alignment = next(iter(alignments), None)
    if alignment is None:
        return oriented, {}
    positions = {int(query): int(reference) + 1
                 for reference, query in zip(*alignment.indices, strict=True)
                 if reference >= 0 and query >= 0}
    return oriented, positions


def best_covered_score(aligner, fragment, references):
    eligible = []
    for reference in references:
        alignment = next(iter(aligner.align(reference, fragment)), None)
        if alignment is None:
            continue
        aligned_bases = sum(int(end - start) for start, end in alignment.aligned[1])
        if 100 * aligned_bases >= MIN_COVERAGE_PERCENT * len(fragment):
            eligible.append(alignment.score)
    return max(eligible, default=None)


def fragment_window(aligner, sequence, coordinates, references, sites, start, length):
    """Use zero-based sample coordinates and one-based reference site positions."""
    end = start + length
    if start < 0 or length < 1 or end > len(sequence):
        raise ValueError("起点和长度须落在所选样本的序列范围内。")
    fragment = sequence[start:end]
    mapped = {coordinates[index]: (index + 1, str(sequence[index])) for index in range(start, end)
              if index in coordinates}
    covered = []
    for position in sorted(sites.keys() & mapped.keys()):
        sample_position, base = mapped[position]
        if base in "ACGT":
            covered.append({**sites[position], "sample_position": sample_position, "base": base})
    scores = [best_covered_score(aligner, fragment, group) for group in references]
    winner = None
    if None in scores:
        status = "insufficient_coverage"
    elif scores[0] == scores[1]:
        status = "tie"
    else:
        status = "favored"
        winner = int(scores[1] > scores[0])
    return {"sequence": str(fragment), "sites": covered, "scores": scores, "status": status,
            "winner": winner, "anchor_start": min(mapped, default=None), "anchor_end": max(mapped, default=None)}


def external_samples(path):
    if not path.exists():
        return {}
    return {sample.id: (sample.description.partition(" ")[2], sample.seq.upper()) for sample in read_fasta(path)}


def fragment_sample_options(groups, external, names):
    available = [{"id": identifier, "species": species, "length": len(sequence), "source": "external"}
                 for identifier, (species, sequence) in external.items() if species in names]
    available.extend({"id": identifier, "species": species, "length": len(sequence), "source": "reference"}
                     for species in names for identifier, sequence in groups[species].items())
    return available


def compare_fragment(groups, external, comparison, identifier, source, start, length):
    names = [item["name"] for item in comparison["species"]]
    if source == "external":
        species, sequence = external.get(identifier, (None, None))
        if species not in names:
            raise ValueError("请选择当前两种鱼的样本。")
    else:
        species = next((name for name in names if identifier in groups[name]), None)
        if species is None:
            raise ValueError("请选择当前两种鱼的样本。")
        sequence = groups[species][identifier]
    if start < 1 or length < 1 or start + length - 1 > len(sequence):
        raise ValueError(f"起点和长度须落在这条 {len(sequence)} bp 的样本内。")

    anchor_record = comparison["anchor"]
    anchor = groups[anchor_record["species"]][anchor_record["id"]]
    aligner = make_aligner()
    oriented, coordinates = orient(aligner, anchor, sequence)
    references = [[orient(aligner, anchor, ref)[0] for ref_id, ref in groups[name].items()
                   if source != "reference" or ref_id != identifier] for name in names]
    sites = {site["position"]: site for site in comparison["sites"]}
    result = fragment_window(aligner, oriented, coordinates, references, sites, start - 1, length)
    winner = result.pop("winner")
    predicted = None if winner is None else names[winner]
    scores = result.pop("scores")
    return {**result, "prediction": predicted, "correct": None if predicted is None else predicted == species,
            "sample": {"id": identifier, "species": species, "source": source, "length": len(oriented),
                       "reverse": oriented != sequence},
            "start": start, "end": start + length - 1, "length": length, "total_sites": len(sites),
            "minimum_coverage_percent": MIN_COVERAGE_PERCENT,
            "groups": [{"species": name, "score": score, "records": len(refs)}
                       for name, score, refs in zip(names, scores, references, strict=True)]}
