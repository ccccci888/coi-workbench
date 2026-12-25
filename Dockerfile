FROM python:3.12-slim-bookworm
ENV PYTHONPATH=/app/src PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 \
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
WORKDIR /app
RUN apt-get update && apt-get install -y --no-install-recommends ncbi-blast+ \
    && rm -rf /var/lib/apt/lists/* && useradd -m -u 10001 demo \
    && mkdir -p /app/var/demo && chown demo:demo /app/var/demo
COPY requirements-workbench.lock.txt ./
RUN python -m pip install --no-cache-dir -r requirements-workbench.lock.txt
COPY src/fishbarcode/ src/fishbarcode/
COPY pyproject.toml ./
RUN python -m pip install --no-cache-dir --no-deps -e . \
    && python -c "import importlib.metadata as m; print(m.version('fishbarcode'))"
COPY app_assets/ app_assets/
COPY data/examples/coi-comparison-external.fasta data/examples/
RUN blastn -version && makeblastdb -version && python -c "from fishbarcode.workbench.assets import Assets, ROOT; Assets(); Assets(ROOT/'app_assets/coi-expanded-v1')"
USER demo
EXPOSE 8000
CMD ["python","-m","uvicorn","fishbarcode.workbench.public:create_public_app","--factory","--host","0.0.0.0","--port","8000","--no-access-log","--limit-concurrency","40"]
