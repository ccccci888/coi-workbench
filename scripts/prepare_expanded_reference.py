"""Build a wider fish COI snapshot and evaluate its candidate decision rules."""
import argparse
from collections import Counter, defaultdict
from itertools import product
import json
from pathlib import Path
import shutil

from fishbarcode.baseline import build_database, digest, identify
from fishbarcode.data import load_barcodes, save_json, write_barcodes
from fishbarcode.policy import guarded_decision, Thresholds
from fishbarcode.split import connected_groups, order_key

ROOT = Path(__file__).resolve().parents[1]
SEED = 20261212
SEARCH = {"task": "megablast", "word_size": 16, "minimum_identity": 85.0}
LENGTH_RANGE = [500, 749]


def partition():
    records = load_barcodes(ROOT / 'data/processed')
    reserved = []
    for name in ('test_known', 'test_unknown'):
        reserved.extend(load_barcodes(ROOT / 'data/splits' / name))
    reserved_samples = {r.sample_id for r in reserved}
    reserved_sequences = {r.sequence_group for r in reserved}
    reserved_species = {r.species for r in load_barcodes(ROOT / 'data/splits/test_unknown')}
    by_species = defaultdict(list)
    excluded = 0
    for group in connected_groups(records):
        if len({r.species for r in group}) != 1:
            raise ValueError('Cross-species linked specimens survived cleaning')
        name = group[0].species
        if name in reserved_species or any(r.sample_id in reserved_samples or r.sequence_group in reserved_sequences for r in group):
            excluded += len(group)
            continue
        by_species[name].append(group)
    ordered = sorted(by_species, key=lambda name: order_key(SEED, name))
    genus_counts = Counter(by_species[name][0][0].genus for name in ordered)
    # Include both close relatives of in-library fish and entirely absent genera.
    close = []
    for name in ordered:
        genus = by_species[name][0][0].genus
        if len(by_species[name]) >= 2 and genus_counts[genus] >= 2:
            close.append(name)
            genus_counts[genus] -= 1
        if len(close) == 32:
            break
    distant = [name for name in ordered if name not in close and len(by_species[name]) >= 2
               and genus_counts[by_species[name][0][0].genus] == 1
               and sum(other.startswith(by_species[name][0][0].genus + ' ') for other in close) == 0][:16]
    assert len(close) == 32 and len(distant) == 16
    calibration_unknown = set(close[::2] + distant[::2])
    test_unknown = set(close[1::2] + distant[1::2])
    known_options = [name for name in ordered if name not in calibration_unknown | test_unknown and len(by_species[name]) >= 3][:240]
    assert len(known_options) == 240
    calibration_known, test_known = set(known_options[::2]), set(known_options[1::2])
    ref, calibration, test = [], [], []
    for name, groups in by_species.items():
        groups.sort(key=lambda g: order_key(SEED, g[0].sequence_group))
        if name in calibration_unknown | test_unknown:
            target = calibration if name in calibration_unknown else test
            target.extend(group[0] for group in groups[:2])
        elif name in calibration_known | test_known:
            target = calibration if name in calibration_known else test
            target.append(groups[0][0])
            ref.extend(r for group in groups[1:] for r in group)
        else:
            ref.extend(r for group in groups for r in group)
    for field in ('sample_id','sequence_group','process_id'):
        ref_keys, cal_keys, test_keys = ({getattr(r, field) for r in rows} for rows in (ref, calibration, test))
        assert not (ref_keys & cal_keys or ref_keys & test_keys or cal_keys & test_keys)
    ref_species = {r.species for r in ref}
    assert not (ref_species & (calibration_unknown | test_unknown))
    return [sorted(rows,key=lambda r:r.process_id) for rows in (ref,calibration,test)], excluded


def evaluate(predictions, rows, reference_species, threshold):
    result = Counter(known=0, unknown=0, correct=0, wrong_known=0, false_unknown=0, top1_known=0)
    for row, prediction in zip(rows,predictions,strict=True):
        assert row.process_id == prediction['query_id']
        known = row.species in reference_species
        result['known' if known else 'unknown'] += 1
        if known and prediction['predicted_species'] == row.species:
            result['top1_known'] += 1
        answer = guarded_decision(prediction,threshold)['assigned_species']
        if answer:
            outcome = ('correct' if answer == row.species else 'wrong_known') if known else 'false_unknown'
            result[outcome] += 1
    return dict(result)


def search_in_batches(rows, output, reference, database):
    predictions = []
    for start in range(0,len(rows),24):
        batch = output / f'batch-{start:03}'
        write_barcodes(batch, rows[start:start+24])
        predictions.extend(identify(batch/'sequences.fasta', reference, database, batch/'search',
                                    ROOT/'tools/blast/bin', threads=4, **SEARCH)['predictions'])
    return predictions


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work',type=Path,default=ROOT/'artifacts/expanded_reference_v1_megablast')
    parser.add_argument('--target',type=Path,default=ROOT/'app_assets/coi-expanded-v1')
    args=parser.parse_args()
    (rows, calibration, test), excluded = partition()
    reference = args.work/'reference'
    database = args.work/'blastdb/reference'
    write_barcodes(reference,rows)
    build_database(reference,database,ROOT/'tools/blast/bin')
    ref_species={r.species for r in rows}
    print(f'Reference: {len(rows)} records, {len(ref_species)} species. Calibration and held-out sets: {len(calibration)} and {len(test)}.',flush=True)
    cal_predictions=search_in_batches(calibration,args.work/'calibration',reference,database)
    grid=[Thresholds(i,c,m) for i,c,m in product((95.,96.,97.,98.,99.),(.80,.90),(.0,.015,.03))]
    scores=[(t,evaluate(cal_predictions,calibration,ref_species,t)) for t in grid]
    def ranking(item):
        t,m=item
        utility = (m['correct'] / m['known'] + 1 - m['false_unknown'] / m['unknown']) / 2
        return utility,-m['false_unknown'],-m['wrong_known'],t.identity_percent,t.coverage_fraction,t.species_margin_fraction
    threshold, cal = max(scores,key=ranking)
    save_json(args.work/'frozen_threshold.json', vars(threshold))
    print(f'Frozen rule: {threshold}. Calibration: {cal}',flush=True)
    test_predictions=search_in_batches(test,args.work/'evaluation',reference,database)
    test_metrics=evaluate(test_predictions,test,ref_species,threshold)
    historical_metrics=evaluate(test_predictions,test,ref_species,Thresholds(95,.8,0))
    result={"seed":SEED,"reference_records":len(rows),"reference_species":len(ref_species),
            "previous_final_reserved_records_excluded":excluded,
            "evaluation_scope":"New specimen/group-disjoint holdout from same original source. Old final test excluded and not evaluated.",
            "search":SEARCH,"thresholds":vars(threshold),"calibration":cal,"held_out":test_metrics,
            "historical_threshold_on_expanded_holdout":historical_metrics,
            "calibration_grid":[{"thresholds":vars(t),"metrics":m} for t,m in scores]}
    save_json(args.work/'summary.json',result)
    target=args.target
    target.mkdir(parents=True,exist_ok=True)
    for source, dest in [('sequences.fasta','reference.fasta'),('metadata.tsv','reference.tsv')]:
        shutil.copyfile(reference/source,target/dest)
    old=ROOT/'app_assets/coi-r66-v1'
    original=json.loads((old/'manifest.json').read_text(encoding='utf-8'))
    shutil.copyfile(old/'examples.json',target/'examples.json')
    manifest={key:original[key] for key in ('dataset','doi','license','attribution')}
    manifest.update(id='coi-expanded-v1',title='鱼类 COI 扩展参考库',records=len(rows),species=len(ref_species),models={},
                    search=SEARCH, expanded_validation={key:result[key] for key in ('evaluation_scope','thresholds','calibration','held_out','historical_threshold_on_expanded_holdout')},
                    single_group_species=sum(count==1 for count in Counter(group[0].species for group in connected_groups(rows)).values()))
    policy={"version":1,"default_method":"tie_guard","reference_sha256":digest(target/'reference.fasta'),
            "reference_metadata_sha256":digest(target/'reference.tsv'),"evaluated_query_length_bp":LENGTH_RANGE,
            "policies":{"tie_guard":{"kind":"tie_guard","thresholds":vars(threshold)}},
            "scope":"Expanded snapshot with source-internal specimen/group holdout. Confidence is not globally calibrated."}
    save_json(target/'policy.json',policy)
    manifest['files']={name:digest(target/name) for name in ('reference.fasta','reference.tsv','policy.json','examples.json')}
    (target/'README.txt').write_text(f"{manifest['attribution']}\nhttps://doi.org/{manifest['doi']}\nhttps://creativecommons.org/licenses/by/4.0/\nGroup-disjoint subset, expanded lookup rules, no trained model weights in this snapshot.\n",encoding='utf-8')
    save_json(target/'manifest.json',manifest)
    save_json(ROOT/'reports/expanded_reference_summary.json',result)
    print(json.dumps(test_metrics),flush=True)


if __name__=='__main__':
    main()
