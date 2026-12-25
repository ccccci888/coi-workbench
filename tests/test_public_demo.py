import tempfile
import unittest

from fastapi.testclient import TestClient

from fishbarcode.workbench.api import create_app


class PublicDemoTests(unittest.TestCase):
    def test_browser_history_and_origin(self):
        origin = "https://fish.example.org"
        with tempfile.TemporaryDirectory() as work:
            app = create_app(work=work, public_host="fish.example.org")
            with TestClient(app, base_url=origin) as client:
                client.get("/")
                payload = {"title": "demo", "fasta_text": ">example\n" + "ACGT" * 40}
                self.assertEqual(client.post("/api/runs", json=payload).status_code, 403)
                client.headers["Origin"] = origin
                job = client.post("/api/runs", json=payload)
                self.assertEqual(job.status_code, 202)
                path = "/api/runs/" + job.json()["id"]
                self.assertEqual(client.get(path).status_code, 200)
                client.cookies.clear()
                client.get("/")
                self.assertEqual(client.get("/api/runs").json(), [])
                self.assertEqual(client.get(path).status_code, 404)
                self.assertEqual(client.get(path + "/export").status_code, 404)
                self.assertEqual(client.post(path + "/replay").status_code, 404)
