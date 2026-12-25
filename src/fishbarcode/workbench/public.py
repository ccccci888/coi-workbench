"""Single-worker HTTPS demo, with an isolated task history per browser."""
from datetime import datetime, timedelta, timezone
import os
import re
import secrets
import shutil
from threading import Lock

from fastapi import HTTPException

from .store import Store, QueueFull


COOKIE = "__Host-coi-demo"


class DemoStore(Store):
    def __init__(self, path):
        super().__init__(path)
        self.submissions = Lock()
        with self.connect() as db:
            db.executescript("""
                CREATE TABLE IF NOT EXISTS owners (
                    run_id TEXT PRIMARY KEY REFERENCES runs(id) ON DELETE CASCADE,
                    visitor TEXT NOT NULL);
                CREATE INDEX IF NOT EXISTS by_visitor ON owners(visitor);
                DROP TRIGGER IF EXISTS immutable_review_delete;
            """)
        self.purge()

    def purge(self):
        cutoff = (datetime.now(timezone.utc) - timedelta(hours=24)).isoformat()
        with self.connect() as db:
            db.execute("BEGIN IMMEDIATE")
            expired = db.execute(
                "SELECT id FROM runs WHERE status IN ('failed','succeeded') AND updated_at < ?",
                (cutoff,)).fetchall()
            db.executemany("DELETE FROM reviews WHERE run_id=?", expired)
            db.executemany("DELETE FROM runs WHERE id=?", expired)
        for row in expired:
            shutil.rmtree(self.path.parent / "runs" / row["id"], ignore_errors=True)

    def start_session(self, request, response):
        self.purge()
        if not re.fullmatch(r"[a-f0-9]{64}", request.cookies.get(COOKIE, "")):
            response.set_cookie(COOKIE, secrets.token_hex(32), httponly=True, secure=True,
                                samesite="lax", max_age=86400)

    @staticmethod
    def visitor(request):
        token = request.cookies.get(COOKIE, "")
        if not re.fullmatch(r"[a-f0-9]{64}", token):
            raise HTTPException(403, "请启用浏览器 Cookie 并刷新页面。")
        return token

    def create_owned(self, request, *args):
        visitor = self.visitor(request)
        cutoff = (datetime.now(timezone.utc) - timedelta(minutes=1)).isoformat()
        with self.submissions:
            self.purge()
            with self.connect() as db:
                recent = db.execute("SELECT count(*) FROM runs WHERE created_at>=?", (cutoff,)).fetchone()[0]
                count = db.execute("SELECT count(*) FROM runs").fetchone()[0]
            if recent >= 10 or count >= 150:
                raise QueueFull("演示服务已达到任务上限，请稍后再试。")
            job = self.create(*args)
            with self.connect() as db:
                db.execute("INSERT INTO owners VALUES (?,?)", (job["id"], visitor))
        return job

    def check_owner(self, request, identifier):
        with self.connect() as db:
            if not db.execute("SELECT 1 FROM owners WHERE run_id=? AND visitor=?",
                              (identifier, self.visitor(request))).fetchone():
                raise KeyError(identifier)

    def list_owned(self, request):
        with self.connect() as db:
            return [dict(row) for row in db.execute("""
                SELECT id,title,method,created_at,updated_at,status,stage,error
                FROM runs JOIN owners ON runs.id=owners.run_id
                WHERE visitor=? ORDER BY created_at DESC LIMIT 100
            """, (self.visitor(request),))]


def create_public_app():
    from .api import create_app
    host = os.environ.get("COI_PUBLIC_HOST") or os.environ.get("RENDER_EXTERNAL_HOSTNAME", "")
    if not re.fullmatch(r"[a-z0-9][a-z0-9.-]*[a-z0-9]", host):
        raise RuntimeError("Set COI_PUBLIC_HOST to the public HTTPS hostname without scheme or path.")
    # A reverse proxy may replace the Host header while preserving browser Origin.
    return create_app(public_host=host, proxy_host=os.getenv("COI_PROXY_HOST"))
