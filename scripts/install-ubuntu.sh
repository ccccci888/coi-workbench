#!/usr/bin/env bash
# Ubuntu 24.04, single-worker service behind the existing HTTPS proxy.
set -Eeuo pipefail
trap 'echo "Installation stopped at line $LINENO. See the error above." >&2' ERR
cd /opt/coi-workbench
test "$EUID" = 0
test -f src/fishbarcode/workbench/public.py
grep -Eq '^COI_PUBLIC_HOST=[a-z0-9.-]+$' .env
if ! systemctl is-active --quiet coi-workbench.service && [[ -n "$(ss -H -lnt 'sport = :18787')" ]]; then
    echo "Port 18787 is busy. No services changed."
    exit 1
fi
export DEBIAN_FRONTEND=noninteractive NEEDRESTART_MODE=l
apt-get update
apt-get install -y --no-install-recommends --no-remove python3-venv ncbi-blast+ curl
blastn -version
makeblastdb -version
umask 022
/usr/bin/python3 -m venv .venv
export PIP_INDEX_URL="${COI_PYPI:-https://mirrors.huaweicloud.com/repository/pypi/simple/}"
export PIP_DISABLE_PIP_VERSION_CHECK=1 PIP_NO_CACHE_DIR=1
if ! .venv/bin/python -m pip install --only-binary=:all: -r requirements-workbench.lock.txt; then
    echo "Retrying pinned dependencies with PyPI"
    export PIP_INDEX_URL=https://pypi.org/simple
    .venv/bin/python -m pip install --only-binary=:all: -r requirements-workbench.lock.txt
fi
.venv/bin/python -m pip install --no-deps -e .
.venv/bin/python -m pip check
chmod a+rx /opt/coi-workbench
chmod -R a+rX src app_assets data
if ! id coi-demo >/dev/null 2>&1; then
    useradd --system --user-group --home-dir /opt/coi-workbench/var/demo --shell /usr/sbin/nologin coi-demo
fi
install -d -m 0700 -o coi-demo -g coi-demo var/demo
runuser -u coi-demo -- .venv/bin/python -c "from fishbarcode.workbench.assets import Assets, ROOT; Assets(); Assets(ROOT/'app_assets/coi-expanded-v1')"
cat >/etc/systemd/system/coi-workbench.service <<'UNIT'
[Unit]
Description=Fish COI Workbench
After=network.target

[Service]
User=coi-demo
WorkingDirectory=/opt/coi-workbench
EnvironmentFile=/opt/coi-workbench/.env
Environment=OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
ExecStart=/opt/coi-workbench/.venv/bin/python -m uvicorn fishbarcode.workbench.public:create_public_app --factory --host 127.0.0.1 --port 18787 --no-access-log --limit-concurrency 20
MemoryMax=512M
CPUQuota=100%
NoNewPrivileges=true
PrivateTmp=true
ProtectSystem=strict
ReadWritePaths=/opt/coi-workbench/var/demo
Restart=on-failure
RestartSec=5

[Install]
WantedBy=multi-user.target
UNIT
systemctl daemon-reload
systemctl enable coi-workbench.service
systemctl restart coi-workbench.service
host=$(sed -n 's/^COI_PUBLIC_HOST=//p' .env)
for i in {1..30}; do
    if curl -fsS -H "Host: $host" --max-time 3 http://127.0.0.1:18787/api/health 2>/dev/null; then
        echo
        echo "Local health check passed. HTTPS proxy still required."
        exit 0
    fi
    sleep 1
done
journalctl -u coi-workbench.service -n 25 --no-pager
exit 1
