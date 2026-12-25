import copy
import io
import json
from pathlib import Path
import sqlite3
import tempfile
import time
import unittest
from unittest.mock import patch
import zipfile

from fastapi.testclient import TestClient
from Bio.Seq import Seq
from fishbarcode.workbench.assets import Assets
from fishbarcode.workbench.api import create_app
from fishbarcode.workbench.comparison import compare_species
from fishbarcode.workbench.inputs import parse_batch, normalized_fasta, sha_bytes
from fishbarcode.workbench.evidence import project, observed_sites
from fishbarcode.workbench.engine import decisions_for, feature_row
from fishbarcode.workbench.export import export_bundle, safe_cell
from fishbarcode.workbench.store import Store, QueueFull


class InputsEvidenceTests(unittest.TestCase):
    def test_untrusted_identifiers_never_enter_blast(self):
        queries = parse_batch('>样本<script> species=Gadus_morhua\n' + 'ACGT'*25)
        self.assertEqual(queries[0].identifier, '样本<script>')
        self.assertEqual(queries[0].source_label, 'Gadus morhua')
        self.assertEqual(normalized_fasta(queries), '>q000001\n' + 'ACGT'*25 + '\n')

    def test_invalid_and_bounded_inputs(self):
        cases = ['', 'ACGT', '>a\nACGT', '>a\n'+'A'*99+'-', '>a\n'+'N'*100,
                 '>a\n'+'A'*100+'\n>a\n'+'A'*100, '>a\n'+'A'*1001,
                 '\n'.join(f'>q{i}\n'+ 'A'*100 for i in range(101)), '>a\n'+'A'*256001]
        for text in cases:
            with self.subTest(text=text[:25]), self.assertRaises(ValueError):
                parse_batch(text)

    def test_gaps_reverse_and_missing_reference_evidence(self):
        self.assertEqual(project({'qstart':3,'qend':1,'qseq':'G-TA','sseq':'CAGT'}), {3:'G',2:'C',1:'A'})
        e=observed_sites('ACGT', [{1:'A',2:'C'},{1:'A',2:'C'}], [{1:'G',2:'T'},{1:'G',2:'T'}])
        self.assertEqual([s['position'] for s in e['sites']], [1,2])
        self.assertEqual(e['comparable_positions'],2)
        self.assertEqual(observed_sites('ACGT',[{1:'A'},None],[{1:'G'}])['diagnostic_count'],0)

    def test_species_comparison_uses_full_groups_and_both_strands(self):
        anchor = Seq("AGTGCAATGCCGTGTACACGATACGTGC")
        other = anchor[:10] + Seq("A") + anchor[11:]
        variant = anchor[:14] + Seq("A") + anchor[15:]
        groups = {"Species a": {"a": anchor, "b": variant.reverse_complement()},
                  "Species b": {"c": other, "d": other[2:].reverse_complement()}}
        result = compare_species(groups, "Species a", "Species b")
        self.assertEqual(result["anchor"]["id"], "a")
        self.assertEqual(result["comparable_positions"], len(anchor) - 2)
        self.assertEqual(result["sites"], [{"position": 11, "left": str(anchor[10]), "right": "A"}])
        self.assertEqual(result["species"][0]["track"][14], "N")
        self.assertEqual(result["species"][1]["track"][:2], "..")
        with self.assertRaises(ValueError):
            compare_species(groups, "Species a", "Species a")

    def test_interactive_fragments_reproduce_the_tuna_experiment(self):
        from fishbarcode.workbench.assets import ROOT

        with tempfile.TemporaryDirectory() as directory:
            assets = Assets(ROOT / "app_assets/coi-expanded-v1")
            with TestClient(create_app(work=directory, assets=assets)) as client:
                pair = {"left": "Thunnus albacares", "right": "Thunnus obesus"}
                comparison = client.get("/api/comparison", params=pair).json()
                sample = next(item for item in comparison["fragment_samples"] if item["id"] == "HQ611138.1")
                self.assertEqual(sample["source"], "external")
                params = {**pair, "sample": sample["id"], "source": sample["source"], "length": 100}
                for start, positions, scores, prediction in (
                    (1, [4], [191, 196], "Thunnus obesus"),
                    (101, [], [200, 200], None),
                    (401, [400], [196, 196], None),
                ):
                    with self.subTest(start=start):
                        response = client.get("/api/comparison/fragment", params={**params, "start": start})
                        self.assertEqual(response.status_code, 200)
                        result = response.json()
                        self.assertEqual([site["position"] for site in result["sites"]], positions)
                        self.assertEqual([item["score"] for item in result["groups"]], scores)
                        self.assertEqual(result["prediction"], prediction)
                invalid = client.get("/api/comparison/fragment", params={**params, "start": sample["length"]})
                self.assertEqual(invalid.status_code, 400)
                reference = next(item for item in comparison["fragment_samples"] if item["source"] == "reference")
                response = client.get("/api/comparison/fragment", params={**pair, "sample": reference["id"],
                                      "source": "reference", "start": 1, "length": 100})
                self.assertEqual(response.status_code, 200)
                counts = {item["species"]: item["records"] for item in response.json()["groups"]}
                self.assertEqual(counts[reference["species"]], 4)


class ModelTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.assets=Assets()
        cls.models=cls.assets.load_models()

    def prediction(self):
        return {'query_id':'q000001','query_length':100,'top_score_tied_species':['Gadus morhua'],
                'candidates':[{'species':'Gadus morhua','genus':'Gadus','identity_percent':99.,'query_coverage_fraction':1.,'bit_score':180.},
                              {'species':'Gadus macrocephalus','genus':'Gadus','identity_percent':97.,'query_coverage_fraction':1.,'bit_score':170.}]}

    def test_exact_feature_definitions(self):
        self.assertEqual(feature_row(self.prediction()),{'length_bp':100,'top_identity':.99,'top_coverage':1.,
                         'top_bits_per_base':1.8,'species_margin':10/180,'runner_observed':1.})

    def test_source_label_does_not_change_algorithm_decisions(self):
        q1=parse_batch('>a species=Gadus_morhua\n'+'A'*100)[0]
        q2=parse_batch('>a species=Homo_sapiens\n'+'A'*100)[0]
        self.assertEqual(decisions_for(self.prediction(),q1,self.assets,self.models),
                         decisions_for(self.prediction(),q2,self.assets,self.models))

    def test_ties_and_scope_fail_closed_all_methods(self):
        p=self.prediction();p['candidates'][1]['bit_score']=180.
        p['top_score_tied_species'].append('Gadus macrocephalus')
        query=parse_batch('>a\n'+'A'*100)[0]
        answers,_=decisions_for(p,query,self.assets,self.models)
        for a in answers.values():
            self.assertIsNone(a['assigned_species'])
            self.assertIn('cross_species_top_score_tie',a['reasons'])
        short=parse_batch('>a\n'+'A'*99)[0]
        p=self.prediction();p['query_length']=99
        answers,_=decisions_for(p,short,self.assets,self.models)
        self.assertTrue(all(a['assigned_species'] is None for a in answers.values()))

    def test_tampered_assets_rejected_before_deserialization(self):
        import shutil
        with tempfile.TemporaryDirectory() as temp:
            target=Path(temp)/'assets';shutil.copytree(self.assets.directory,target)
            (target/'rf_base.joblib').write_bytes(b'untrusted')
            with patch('joblib.load') as loader, self.assertRaises(ValueError):
                Assets(target).load_models()
            loader.assert_not_called()


def fake_engine(job,directory,progress):
    directory.mkdir(parents=True,exist_ok=True)
    progress('scoring')
    rows=[{**q.metadata(),'methods':{'blast':{'assigned_species':None}},'workflow_status':'needs_review','flags':[]}
          for q in parse_batch(job['fasta_text'])]
    return {'queries':rows,'manifest':{},'summary':{'total':len(rows),'assigned':0,'needs_review':len(rows)}}


class PersistenceAPITests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.work=Path(self.temp.name)
        self.app=create_app(self.work,engine=fake_engine)
        self.client=TestClient(self.app);self.client.__enter__()

    def tearDown(self):
        self.client.__exit__(None,None,None);self.temp.cleanup()

    def completed_job(self):
        response=self.client.post('/api/runs',json={'title':'测试','method':'blast','fasta_text':'>a\n'+'ACGT'*25})
        self.assertEqual(response.status_code,202)
        identifier=response.json()['id']
        for _ in range(500):
            job=self.client.get('/api/runs/'+identifier).json()
            if job['status']=='succeeded': return job
            time.sleep(.01)
        self.fail('Worker did not finish')

    def test_submit_persist_review_append_and_replay(self):
        job=self.completed_job();identifier=job['id'];path=f'/api/runs/{identifier}/queries/q000001/reviews'
        before=job['result']
        for verdict in ['unresolved','rejected']:
            result=self.client.post(path,json={'verdict':verdict,'reviewer':'测试者','note':'保留比对证据'})
            self.assertEqual(result.status_code,201)
        after=self.client.get('/api/runs/'+identifier).json()
        self.assertEqual(after['result'],before);self.assertEqual(len(after['reviews']),2)
        with self.app.state.store.connect() as db, self.assertRaises(sqlite3.IntegrityError):
            db.execute('DELETE FROM reviews')
        replay=self.client.post(f'/api/runs/{identifier}/replay')
        self.assertEqual(replay.status_code,202)
        replayed=self.client.get('/api/runs/'+replay.json()['id']).json()
        self.assertEqual(replayed['replay_of'],identifier);self.assertEqual(replayed['reviews'],[])
        reopened=Store(self.work/'workbench.sqlite3')
        self.assertEqual(len(reopened.reviews(identifier)),2)

    def test_local_origin_host_and_payload_boundaries(self):
        self.assertEqual(self.client.get('/').status_code,200)
        self.assertIn("script-src 'self'",self.client.get('/').headers['content-security-policy'])
        self.assertEqual(self.client.post('/api/runs',headers={'Origin':'https://evil.example'},json={}).status_code,403)
        self.assertEqual(self.client.get('/api/health',headers={'Host':'evil.example'}).status_code,400)
        self.assertEqual(self.client.post('/api/runs',content='x'*300001).status_code,413)
        self.assertEqual(self.client.get('/api/runs/not-a-uuid').status_code,404)
        self.assertEqual(self.client.post('/api/runs',json={'fasta_text':'>a\nACGT'}).status_code,400)
        self.assertEqual(self.client.post('/api/runs',json={'fasta_text':'>a\n'+'A'*100,'method':'made-up'}).status_code,422)

    def test_webp_reference_photo_has_image_content_type(self):
        response = self.client.head("/static/fish-images/carcharhinus-tilstoni.webp")
        self.assertEqual(response.status_code, 200)
        self.assertEqual(response.headers["content-type"], "image/webp")

    def test_review_requires_real_query_and_nonempty_evidence(self):
        job=self.completed_job();path=f"/api/runs/{job['id']}/queries/not-real/reviews"
        payload={'verdict':'unresolved','reviewer':'test','note':'evidence'}
        self.assertEqual(self.client.post(path,json=payload).status_code,400)
        payload['note']=' '
        self.assertEqual(self.client.post(path.replace('not-real','q000001'),json=payload).status_code,400)

    def test_queue_limit_and_interrupted_recovery(self):
        with tempfile.TemporaryDirectory() as temp:
            store=Store(Path(temp)/'store.sqlite3')
            jobs=[store.create('x','blast','>a\n'+'A'*100,'hash') for _ in range(8)]
            with self.assertRaises(QueueFull): store.create('x','blast','x','hash')
            store.update(jobs[0]['id'],'running','searching')
            self.assertEqual(len(store.recover()),7)
            self.assertEqual(store.get(jobs[0]['id'])['stage'],'interrupted')

    def test_export_checksums_and_csv_formula_escaping(self):
        job=self.app.state.store.create('x','blast','>=SUM(1)\n'+'A'*100,Assets().manifest_hash)
        result=fake_engine(job,self.work/'job',lambda stage:None)
        job.update(status='succeeded',result=result)
        search=self.work/'job/search';search.mkdir()
        for name in ['hits.tsv','run.json','predictions.json']:(search/name).write_text('test')
        data=export_bundle(job,[],Assets(),self.work/'job')
        with zipfile.ZipFile(io.BytesIO(data)) as archive:
            checks=json.loads(archive.read('SHA256SUMS.json'))
            self.assertTrue(all(sha_bytes(archive.read(name))==digest for name,digest in checks.items()))
            self.assertIn("'=SUM(1)",archive.read('summary.csv').decode('utf-8-sig'))
            self.assertIn('assets/rf_base.joblib',archive.namelist())
        self.assertEqual(safe_cell('  +cmd'),"'  +cmd")


if __name__=='__main__':unittest.main()
