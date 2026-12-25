"""Compare COI reference groups in the coordinates of one reference sequence."""
from collections import defaultdict
from csv import DictReader

from Bio import Align

from fishbarcode.data import read_fasta
from .evidence import observed_sites


def reference_groups(directory):
    with (directory / "reference.tsv").open(encoding="utf-8", newline="") as handle:
        species = {row["process_id"]: row["species"] for row in DictReader(handle, delimiter="\t")}
    groups = defaultdict(dict)
    for record in read_fasta(directory / "reference.fasta"):
        groups[species[record.id]][record.id] = record.seq.upper()
    return dict(groups)


def make_aligner():
    return Align.PairwiseAligner(mode="local", match_score=2, mismatch_score=-3,
                                 open_gap_score=-5, extend_gap_score=-2)


def align_bases(aligner, anchor, sequence):
    forward = aligner.align(anchor, sequence)
    reverse = aligner.align(anchor, sequence.reverse_complement())
    best = max((forward, reverse), key=lambda alignments: alignments.score)
    alignment = next(iter(best), None)
    if alignment is None:
        return {}
    position = int(alignment.coordinates[0, 0])
    bases = {}
    for anchor_base, sample_base in zip(alignment[0], alignment[1], strict=True):
        if anchor_base != "-":
            position += 1
            if sample_base in "ACGT":
                bases[position] = sample_base
    return bases


def base_track(positions, projections):
    track = []
    for position in positions:
        bases = {projection.get(position) for projection in projections}
        if None in bases:
            track.append(".")
        else:
            track.append(bases.pop() if len(bases) == 1 else "N")
    return "".join(track)


def compare_species(groups, left, right):
    if left == right:
        raise ValueError("请选择两种不同的鱼。")
    if left not in groups or right not in groups:
        raise ValueError("请从本地参考库的鱼种列表中选择。")
    names = (left, right)
    references = [(name, identifier, sequence) for name in names
                  for identifier, sequence in groups[name].items()]
    anchor_species, anchor_id, anchor = min(
        references, key=lambda record: (-sum(base in "ACGT" for base in record[2]), record[1], record[0])
    )
    aligner = make_aligner()
    projections = [[align_bases(aligner, anchor, sequence) for sequence in groups[name].values()]
                   for name in names]
    evidence = observed_sites(str(anchor), *projections)
    return {
        "anchor": {"id": anchor_id, "species": anchor_species, "length": len(anchor)},
        "species": [{"name": name, "records": len(group), "track": base_track(range(1, len(anchor) + 1), group)}
                    for name, group in zip(names, projections, strict=True)],
        "comparable_positions": evidence["comparable_positions"],
        "diagnostic_count": evidence["diagnostic_count"],
        "sites": [{"position": site["position"], "left": site["top"], "right": site["runner"]}
                  for site in evidence["sites"]],
    }
