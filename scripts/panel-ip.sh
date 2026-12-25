#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
ip=${1:?Usage: bash scripts/panel-ip.sh IP [webroot]}
[[ "$ip" =~ ^([0-9]{1,3}\.){3}[0-9]{1,3}$ ]] || exit 2
root=${2:-/www/wwwroot/$ip}
[[ -d "$root" && -x /etc/init.d/nginx ]] || { echo "Check the IP site's webroot and BaoTa Nginx installation."; exit 1; }
docker compose version
export COI_PUBLIC_HOST=$ip
docker compose config --quiet
state="/opt/coi-certs/$ip"
install -d -m 700 "$state"
docker compose up -d --build --wait
docker run --rm -it -v "$state:/etc/letsencrypt" -v "$root:/webroot" certbot/certbot:latest \
    certonly --preferred-profile shortlived --webroot --webroot-path /webroot \
    --ip-address "$ip" --cert-name "$ip" --keep-until-expiring
cat <<EOF
Add the following INSIDE the IP site's server block (replace any existing location / block):
    listen 443 ssl;
    ssl_certificate $state/live/$ip/fullchain.pem;
    ssl_certificate_key $state/live/$ip/privkey.pem;
    location ^~ /.well-known/acme-challenge/ { root "$root"; }
    location / {
        if (\$scheme = http) { return 301 https://$ip\$request_uri; }
        proxy_pass http://127.0.0.1:18787;
        proxy_set_header Host \$host;
        proxy_set_header X-Forwarded-Proto https;
        proxy_cache off;
    }
EOF
