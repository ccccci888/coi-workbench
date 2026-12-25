"""Verify the expanded default and legacy snapshot through real local jobs."""
import io
import json
from pathlib import Path
import tempfile
import time
from zipfile import ZipFile

from fastapi.testclient import TestClient
from fishbarcode.data import load_barcodes
from fishbarcode.policy import guarded_decision, Thresholds
from fishbarcode.workbench.api import create_app

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / 'artifacts/expanded_reference_v1_megablast'


def checked_samples():
    manifest = json.loads((WORK/'summary.json').read_text(encoding='utf-8'))
    threshold = Thresholds(**manifest['thresholds'])
    ref_species = {row.species for row in load_barcodes(WORK/'reference')}
    old_ref = {row.species for row in load_barcodes(ROOT/'artifacts/reference_coverage/ref4/reference')}
    known = unknown = None
    for batch in sorted((WORK/'evaluation').glob('batch-*')):
        predictions = json.loads((batch/'search/predictions.json').read_text(encoding='utf-8'))
        for row,prediction in zip(load_barcodes(batch),predictions,strict=True):
            assert row.process_id == prediction['query_id']
            answer = guarded_decision(prediction,threshold)['assigned_species']
            if known is None and row.species not in old_ref and answer == row.species:
                known = row
            if unknown is None and row.species not in ref_species and answer is None:
                unknown = row
        if known and unknown:
            return known, unknown
    raise AssertionError('Expected a correct new species and a rejected unknown in the verified set')


def done(client, response):
    assert response.status_code == 202, response.text
    identifier = response.json()['id']
    deadline = time.monotonic() + 90
    while time.monotonic() < deadline:
        job = client.get(f'/api/runs/{identifier}').json()
        if job['status'] == 'succeeded':
            return job
        assert job['status'] != 'failed', job['error']
        time.sleep(.12)
    raise TimeoutError(identifier)


def main():
    in_library, outside = checked_samples()
    with tempfile.TemporaryDirectory(dir=ROOT/'var') as working, TestClient(create_app(work=working)) as client:
        ref = client.get('/api/reference').json()
        assert ref['id'] == 'coi-expanded-v1' and ref['species'] == 1763
        assert [item['id'] for item in ref['available_libraries']] == ['coi-expanded-v1','coi-r66-v1']
        fasta = f'>known\n{in_library.sequence}\n>outside\n{outside.sequence}\n'
        reject_bad_method = client.post('/api/runs',json={'fasta_text':fasta,'method':'rf_base'})
        assert reject_bad_method.status_code == 400
        expanded = done(client, client.post('/api/runs',json={'fasta_text':fasta}))
        first, second = expanded['result']['queries']
        assert first['methods']['blast']['assigned_species'] == in_library.species
        assert second['methods']['blast']['assigned_species'] is None
        assert set(first['methods']) == {'blast'}
        assert expanded['result']['manifest']['asset_manifest']['id'] == 'coi-expanded-v1'
        for original, version in [(expanded,'coi-expanded-v1'), (done(client,client.post('/api/runs',json={'fasta_text':fasta,'reference_version':'coi-r66-v1','method':'rf_base'})), 'coi-r66-v1')]:
            identifier = original['id']
            rerun = done(client,client.post(f'/api/runs/{identifier}/replay'))
            assert rerun['snapshot_sha256'] == original['snapshot_sha256']
            assert rerun['result']['queries'] == original['result']['queries']
            exported = client.get(f'/api/runs/{identifier}/export')
            assert exported.status_code == 200, exported.text
            with ZipFile(io.BytesIO(exported.content)) as bundle:
                assert json.loads(bundle.read('assets/manifest.json'))['id'] == version
    print(json.dumps({'new_reference_species':in_library.species,'new_reference_process_id':in_library.process_id,
                      'rejected_absent_species':outside.species,'rejected_process_id':outside.process_id,
                      'both_snapshots_replay_and_export':True},ensure_ascii=True))


if __name__ == '__main__':
    main()
