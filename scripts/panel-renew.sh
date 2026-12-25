#!/usr/bin/env bash
set -euo pipefail
ip=${1:?Usage: bash scripts/panel-renew.sh IP [webroot]}
[[ "$ip" =~ ^([0-9]{1,3}\.){3}[0-9]{1,3}$ ]] || exit 2
root=${2:-/www/wwwroot/$ip}
state="/opt/coi-certs/$ip"
cert="$state/live/$ip/fullchain.pem"
[[ -d "$root" && -s "$cert" ]] || exit 1
docker run --rm -v "$state:/etc/letsencrypt" -v "$root:/webroot" certbot/certbot:latest \
    renew --cert-name "$ip" --quiet
if [[ ! -e "$state/reloaded" || "$cert" -nt "$state/reloaded" ]]; then
    /www/server/nginx/sbin/nginx -t
    /etc/init.d/nginx reload
    touch "$state/reloaded"
fi
