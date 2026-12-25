"""Real local API acceptance; uses previously evaluated external data, never final test."""
import csv
import io
import json
import os
from pathlib import Path
import time
import zipfile
import httpx
from fishbarcode.workbench.inputs import sha_bytes

ROOT=Path(__file__).resolve().parents[1]
output=Path(os.environ.get('COI_QA_OUTPUT', ROOT/'var/qa'))
output.mkdir(parents=True,exist_ok=True)
client=httpx.Client(base_url=os.environ.get('COI_QA_URL', 'http://127.0.0.1:8787'),timeout=20,trust_env=False)
reference_version='coi-r66-v1'
sources=json.loads((ROOT/'artifacts/external_validation/accepted_sources.json').read_text(encoding='utf-8'))
old_features={q['query_id']:q['features'] for q in json.loads((ROOT/'artifacts/external_validation/ref4/features.json').read_text())}
with (ROOT/'artifacts/external_validation/native_decisions.tsv').open(encoding='utf-8') as handle:
    old_decisions={(q['method'],q['query_id']):q for q in csv.DictReader(handle,delimiter='\t')}


def request(method,url,**kwargs):
    r=client.request(method,url,**kwargs);r.raise_for_status();return r


def wait(identifier):
    deadline=time.monotonic()+120
    while time.monotonic()<deadline:
        job=request('GET','/api/runs/'+identifier).json()
        if job['status']=='succeeded':return job
        if job['status']=='failed':raise AssertionError(job['error'])
        time.sleep(.2)
    raise AssertionError('Job timed out')


fasta=''.join(f">{q['accession']} species={q['target_species'].replace(' ','_')}\n{q['sequence']}\n" for q in sources)
identifier=request('POST','/api/runs',json={'title':'验收 · 73条既有外部序列','reference_version':reference_version,'method':'blast','fasta_text':fasta}).json()['id']
job=wait(identifier)
checks=0
max_score_delta=0.
for q in job['result']['queries']:
    for feature,value in q['features'].items():
        assert abs(value-old_features[q['identifier']][feature])<1e-12,(q['identifier'],feature)
        checks+=1
    for method in ['rf_base','lr_base']:
        old=old_decisions[('ref4_'+method,q['identifier'])]
        answer=q['methods'][method]
        delta=abs(answer['support_score']-float(old['acceptance_score']))
        max_score_delta=max(max_score_delta,delta)
        assert delta<1e-12,(q['identifier'],method,delta)
        assert answer['assigned_species']==(old['assigned_species'] or None),(q['identifier'],method)
        checks+=2

replayed=wait(request('POST',f'/api/runs/{identifier}/replay').json()['id'])
assert job['result']['queries']==replayed['result']['queries']
for method in ['rf_base','lr_base']:
    examples=sources[:3]
    data=''.join(f">{q['accession']}\n{q['sequence']}\n" for q in examples)
    alternate=wait(request('POST','/api/runs',json={'title':'验收 · '+method,'reference_version':reference_version,'method':method,'fasta_text':data}).json()['id'])
    assert alternate['result']['manifest']['method']==method
    assert len(alternate['result']['queries'])==3

data=request('GET',f'/api/runs/{identifier}/export').content
(output/'acceptance-evidence.zip').write_bytes(data)
with zipfile.ZipFile(io.BytesIO(data)) as archive:
    checksums=json.loads(archive.read('SHA256SUMS.json'))
    assert all(sha_bytes(archive.read(name))==expected for name,expected in checksums.items())
    destination=output/'accepted-bundle'
    destination.mkdir(exist_ok=True)
    # Only extract fixed, validated paths from our own local export.
    for item in archive.infolist():
        target=(destination/item.filename).resolve()
        assert target.is_relative_to(destination.resolve())
        target.parent.mkdir(parents=True,exist_ok=True)
        target.write_bytes(archive.read(item))
report={'passed':True,'run_id':identifier,'native_external_queries':len(sources),'feature_and_decision_checks':checks,
        'max_model_score_delta':max_score_delta,'same_snapshot_replay_identical':True,'alternate_primary_methods':2,
        'export_checksum_files':len(checksums),'original_final_test_used':False}
(output/'acceptance.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(report))
