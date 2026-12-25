"""HTTP interface for local use and isolated public demos."""
from contextlib import asynccontextmanager
from functools import lru_cache
import json
import mimetypes
from pathlib import Path
from typing import Literal
from uuid import UUID

from fastapi import FastAPI, HTTPException, Query, Request, Response
from fastapi.responses import FileResponse, HTMLResponse
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field
from starlette.middleware.trustedhost import TrustedHostMiddleware

from .assets import Assets, METHODS, ROOT
from .comparison import compare_species, reference_groups
from .fragments import compare_fragment, external_samples, fragment_sample_options
from .engine import Engine
from .export import export_bundle
from .inputs import parse_batch
from .service import Service
from .store import Store, QueueFull


class LocalBoundary:
    def __init__(self, app, public_host=None):
        self.app = app
        self.origin = f"https://{public_host}".encode() if public_host else None

    async def __call__(self, scope, receive, send):
        if scope["type"] != "http":
            return await self.app(scope, receive, send)
        headers = dict(scope["headers"])
        origin = headers.get(b"origin")
        expected = self.origin or b"http://" + headers.get(b"host", b"")
        if origin and origin != expected:
            return await self.reject(send, 403, b"Foreign origin rejected")
        if self.origin and scope["method"] == "POST" and origin != expected:
            return await self.reject(send, 403, b"Same-origin request required")
        body = bytearray()
        while True:
            message = await receive()
            if message["type"] == "http.disconnect":
                return
            body.extend(message.get("body", b""))
            if len(body) > 300_000:
                return await self.reject(send, 413, b"Request too large")
            if not message.get("more_body", False):
                break
        delivered = False
        async def replay():
            nonlocal delivered
            if not delivered:
                delivered = True
                return {"type": "http.request", "body": bytes(body), "more_body": False}
            return await receive()
        async def secured(message):
            if message["type"] == "http.response.start":
                message.setdefault("headers", []).extend([
                    (b"x-content-type-options", b"nosniff"),
                    (b"content-security-policy", b"default-src 'self'; script-src 'self'; style-src 'self'; img-src 'self' data:; frame-ancestors 'none'; base-uri 'none'; form-action 'self'"),
                    (b"cache-control", b"no-store")])
            await send(message)
        await self.app(scope, replay, secured)

    @staticmethod
    async def reject(send, status, body):
        await send({"type": "http.response.start", "status": status, "headers": [(b"content-type", b"text/plain")]})
        await send({"type": "http.response.body", "body": body})


class NewRun(BaseModel):
    title: str = Field(default="未命名分析", min_length=1, max_length=80)
    method: Literal["blast", "rf_base", "lr_base"] = "blast"
    fasta_text: str = Field(min_length=1, max_length=256_000)
    reference_version: str | None = Field(default=None, max_length=40)


class Review(BaseModel):
    verdict: Literal["supported", "unresolved", "rejected"]
    reviewer: str = Field(min_length=1, max_length=60)
    note: str = Field(min_length=1, max_length=2000)


def create_app(work=None, assets=None, engine=None, *, public_host=None, proxy_host=None):
    work = Path(work or ROOT / ("var/demo" if public_host else "var/workbench")).resolve()
    if assets is None:
        legacy = Assets()
        expanded_path = ROOT / "app_assets/coi-expanded-v1"
        assets = Assets(expanded_path) if (expanded_path / "manifest.json").exists() else legacy
        libraries = {library.manifest["id"]: library for library in (assets, legacy)}
    else:
        legacy = assets
        libraries = {assets.manifest["id"]: assets}
    by_hash = {library.manifest_hash: library for library in libraries.values()}
    if public_host:
        from .public import DemoStore
        store = DemoStore(work / "demo.sqlite3")
    else:
        store = Store(work / "workbench.sqlite3")
    engines = {fingerprint: Engine(library, work if library.manifest["id"] == "coi-r66-v1"
                                   else work / "snapshots" / library.manifest["id"])
               for fingerprint, library in by_hash.items()}

    def run_with_snapshot(job, directory, progress):
        runner = engines.get(job["snapshot_sha256"])
        if runner is None:
            raise ValueError("找不到任务绑定的参考库版本。")
        return runner(job, directory, progress)

    service = Service(store, engine or run_with_snapshot, work)

    @asynccontextmanager
    async def lifespan(app):
        service.start()
        yield
        service.close()

    app = FastAPI(title="COI Workbench", lifespan=lifespan)
    app.state.store, app.state.service = store, service
    app.add_middleware(LocalBoundary, public_host=public_host)
    hosts = [proxy_host or public_host] if public_host else ["127.0.0.1", "localhost", "testserver"]
    app.add_middleware(TrustedHostMiddleware, allowed_hosts=hosts)

    def get_job(identifier, request):
        try:
            if str(UUID(identifier)) != identifier:
                raise ValueError()
            if public_host:
                store.check_owner(request, identifier)
            return store.get(identifier)
        except (KeyError, ValueError):
            raise HTTPException(404, "任务不存在。")

    def submit(request, title, method, fasta_text, library, replay_of=None):
        try:
            library.validate()
            if method != "blast" and method not in library.manifest["models"]:
                raise ValueError("当前参考库仅支持 BLAST，已训练模型适用于 66 种鱼类实验库。")
            parse_batch(fasta_text)
            if not title.strip():
                raise ValueError("任务名称不能为空。")
            args = (title.strip(), method, fasta_text, library.manifest_hash, replay_of)
            job = store.create_owned(request, *args) if public_host else store.create(*args)
        except QueueFull as exc:
            raise HTTPException(429, str(exc))
        except ValueError as exc:
            raise HTTPException(400, str(exc))
        service.enqueue(job["id"])
        return {"id": job["id"], "status": job["status"]}

    @app.get("/api/health")
    def health():
        return {"status": "ok", "reference_version": assets.manifest["id"]}

    @app.get("/api/reference")
    def reference():
        return {**assets.manifest, "snapshot_sha256": assets.manifest_hash,
                "policy": assets.policy, "research": legacy.manifest,
                "methods": {key: METHODS[key] for key in ["blast", *assets.manifest["models"]]},
                "available_libraries": [{"id": library.manifest["id"], "title": library.manifest["title"],
                                         "records": library.manifest["records"], "species": library.manifest["species"],
                                         "methods": {key: METHODS[key] for key in ["blast", *library.manifest["models"]]}}
                                        for library in libraries.values()]}

    @app.get("/api/examples")
    def examples():
        return json.loads((assets.directory / "examples.json").read_text(encoding="utf-8"))

    @lru_cache(maxsize=1)
    def comparison_reference():
        assets.validate()
        return reference_groups(assets.directory)

    @lru_cache(maxsize=1)
    def comparison_samples():
        return external_samples(ROOT / "data/examples/coi-comparison-external.fasta")

    @lru_cache(maxsize=64)
    def comparison_result(left, right):
        try:
            return compare_species(comparison_reference(), left, right)
        except ValueError as exc:
            raise HTTPException(400, str(exc)) from exc

    @app.get("/api/species")
    def species_catalog():
        groups = comparison_reference()
        return {"reference_version": assets.manifest["id"],
                "species": [{"name": name, "records": len(groups[name])} for name in sorted(groups)]}

    @app.get("/api/comparison")
    def comparison(left: str = Query(min_length=1, max_length=100),
                   right: str = Query(min_length=1, max_length=100)):
        result = comparison_result(left, right)
        samples = fragment_sample_options(comparison_reference(), comparison_samples(), (left, right))
        return {**result, "reference_version": assets.manifest["id"], "snapshot_sha256": assets.manifest_hash,
                "fragment_samples": samples}

    @app.get("/api/comparison/fragment")
    def fragment(source: Literal["external", "reference"], sample: str = Query(min_length=1, max_length=100),
                 start: int = Query(ge=1), length: int = Query(ge=1),
                 left: str = Query(min_length=1, max_length=100), right: str = Query(min_length=1, max_length=100)):
        result = comparison_result(left, right)
        try:
            return compare_fragment(comparison_reference(), comparison_samples(), result, sample, source, start, length)
        except ValueError as exc:
            raise HTTPException(400, str(exc)) from exc

    @app.get("/api/runs")
    def listing(request: Request):
        return store.list_owned(request) if public_host else store.listing()

    @app.post("/api/runs", status_code=202)
    def create(payload: NewRun, request: Request):
        library = assets if payload.reference_version is None else libraries.get(payload.reference_version)
        if library is None:
            raise HTTPException(400, "参考库版本不存在。")
        return submit(request, payload.title, payload.method, payload.fasta_text, library)

    @app.get("/api/runs/{identifier}")
    def run(identifier: str, request: Request):
        job = get_job(identifier, request)
        job.pop("fasta_text")
        job["reviews"] = store.reviews(identifier)
        return job

    @app.post("/api/runs/{identifier}/replay", status_code=202)
    def replay(identifier: str, request: Request):
        job = get_job(identifier, request)
        library = by_hash.get(job["snapshot_sha256"])
        if library is None:
            raise HTTPException(409, "找不到原任务的参考库版本，无法重跑。")
        return submit(request, (job["title"][:73] + " · 重跑"), job["method"], job["fasta_text"], library, identifier)

    @app.post("/api/runs/{identifier}/queries/{key}/reviews", status_code=201)
    def review(identifier: str, key: str, payload: Review, request: Request):
        get_job(identifier, request)
        if not payload.reviewer.strip() or not payload.note.strip():
            raise HTTPException(400, "复核人和依据不能为空。")
        try:
            return store.add_review(identifier, key, payload.verdict, payload.reviewer.strip(), payload.note.strip())
        except ValueError as exc:
            raise HTTPException(400, str(exc))

    @app.get("/api/runs/{identifier}/export")
    def export(identifier: str, request: Request):
        job = get_job(identifier, request)
        if job["status"] != "succeeded":
            raise HTTPException(409, "任务完成后才可导出。")
        library = by_hash.get(job["snapshot_sha256"])
        if library is None:
            raise HTTPException(409, "找不到原任务的参考库版本，无法导出。")
        try:
            bundle = export_bundle(job, store.reviews(identifier), library, work / "runs" / identifier)
        except ValueError as exc:
            raise HTTPException(409, str(exc))
        return Response(bundle, media_type="application/zip", headers={"Content-Disposition": f'attachment; filename="coi-{identifier}.zip"'})

    static = Path(__file__).parent / "static"
    mimetypes.add_type("image/webp", ".webp")
    app.mount("/static", StaticFiles(directory=static), name="static")

    @app.get("/")
    def index(request: Request):
        if public_host:
            page = (static / "index.html").read_text(encoding="utf-8")
            response = HTMLResponse(page.replace("输入和分析记录保存在本机",
                "公网演示 · 序列及复核信息提交到服务器，记录临时保存。请仅使用公开样本。"),
                headers={"Cache-Control": "private, no-store"})
            store.start_session(request, response)
            return response
        return FileResponse(static / "index.html")

    return app
