"""SQLite job persistence and append-only review history."""
from contextlib import contextmanager
from datetime import datetime, timezone
import json
import sqlite3
import uuid


def now():
    return datetime.now(timezone.utc).isoformat()


class QueueFull(ValueError):
    pass


class Store:
    def __init__(self, path):
        self.path = path
        path.parent.mkdir(parents=True, exist_ok=True)
        with self.connect() as db:
            db.executescript('''
                PRAGMA journal_mode=WAL;
                CREATE TABLE IF NOT EXISTS runs (
                  id TEXT PRIMARY KEY, title TEXT NOT NULL, method TEXT NOT NULL,
                  created_at TEXT NOT NULL, updated_at TEXT NOT NULL, status TEXT NOT NULL,
                  stage TEXT NOT NULL, fasta_text TEXT NOT NULL, snapshot_sha256 TEXT NOT NULL,
                  replay_of TEXT, result TEXT, error TEXT);
                CREATE TABLE IF NOT EXISTS reviews (
                  id INTEGER PRIMARY KEY AUTOINCREMENT, run_id TEXT NOT NULL REFERENCES runs(id),
                  query_key TEXT NOT NULL, created_at TEXT NOT NULL, verdict TEXT NOT NULL,
                  reviewer TEXT NOT NULL, note TEXT NOT NULL);
                CREATE TRIGGER IF NOT EXISTS immutable_review_update BEFORE UPDATE ON reviews
                  BEGIN SELECT RAISE(ABORT, 'Reviews are append-only'); END;
                CREATE TRIGGER IF NOT EXISTS immutable_review_delete BEFORE DELETE ON reviews
                  BEGIN SELECT RAISE(ABORT, 'Reviews are append-only'); END;
            ''')

    @contextmanager
    def connect(self):
        db = sqlite3.connect(self.path, timeout=15)
        db.row_factory = sqlite3.Row
        db.execute("PRAGMA foreign_keys=ON")
        try:
            with db:
                yield db
        finally:
            db.close()

    def create(self, title, method, fasta_text, snapshot, replay_of=None):
        identifier, timestamp = str(uuid.uuid4()), now()
        with self.connect() as db:
            db.execute("BEGIN IMMEDIATE")
            if db.execute("SELECT count(*) FROM runs WHERE status IN ('queued','running')").fetchone()[0] >= 8:
                raise QueueFull("任务队列已满，请等待当前任务完成。")
            db.execute("INSERT INTO runs VALUES (?,?,?,?,?,?,?,?,?,?,?,?)",
                       (identifier, title, method, timestamp, timestamp, "queued", "queued", fasta_text, snapshot, replay_of, None, None))
        return self.get(identifier)

    def get(self, identifier):
        with self.connect() as db:
            row = db.execute("SELECT * FROM runs WHERE id=?", (identifier,)).fetchone()
        if row is None:
            raise KeyError(identifier)
        result = dict(row)
        result["result"] = json.loads(result["result"]) if result["result"] else None
        return result

    def listing(self):
        with self.connect() as db:
            return [dict(r) for r in db.execute("SELECT id,title,method,created_at,updated_at,status,stage,error FROM runs ORDER BY created_at DESC LIMIT 100")]

    def update(self, identifier, status, stage, result=None, error=None):
        with self.connect() as db:
            db.execute("UPDATE runs SET status=?,stage=?,updated_at=?,result=?,error=? WHERE id=?",
                       (status, stage, now(), json.dumps(result, ensure_ascii=False) if result else None, error, identifier))

    def recover(self):
        with self.connect() as db:
            db.execute("UPDATE runs SET status='failed',stage='interrupted',error='上次运行被中断，请重新运行。',updated_at=? WHERE status='running'", (now(),))
            return [r[0] for r in db.execute("SELECT id FROM runs WHERE status='queued' ORDER BY created_at")]

    def reviews(self, identifier, query_key=None):
        sql, args = "SELECT * FROM reviews WHERE run_id=?", [identifier]
        if query_key:
            sql += " AND query_key=?"
            args.append(query_key)
        with self.connect() as db:
            return [dict(r) for r in db.execute(sql + " ORDER BY id", args)]

    def add_review(self, identifier, key, verdict, reviewer, note):
        job = self.get(identifier)
        if job["status"] != "succeeded" or key not in {q["key"] for q in job["result"]["queries"]}:
            raise ValueError("只能复核已完成任务中的序列。")
        with self.connect() as db:
            db.execute("INSERT INTO reviews(run_id,query_key,created_at,verdict,reviewer,note) VALUES (?,?,?,?,?,?)",
                       (identifier, key, now(), verdict, reviewer, note))
        return self.reviews(identifier, key)
