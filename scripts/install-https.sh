#!/usr/bin/env bash
set -Eeuo pipefail
trap 'echo "Stopped at line $LINENO. See the message above."' ERR
cd /opt/coi-workbench
ip=$(sed -n 's/^COI_PUBLIC_HOST=//p' .env)
[[ "$ip" =~ ^([0-9]{1,3}\.){3}[0-9]{1,3}$ && $EUID == 0 ]]
ng=/www/server/nginx/sbin/nginx
conf=/www/server/panel/vhost/nginx/coi-workbench-https.conf
base=/opt/coi-https
test -x "$ng"
"$ng" -t
curl -fsS --max-time 8 -H "Host: $ip" http://127.0.0.1:18787/api/health
echo
if [[ -e "$conf" ]]; then
    grep -qxF "# COI dedicated HTTPS $ip" "$conf" || { echo "Existing site configuration found. Stopping."; exit 1; }
elif [[ -n "$(ss -H -lnt 'sport = :443')" ]]; then
    echo '443 already in use. Stopping without changing Nginx.'
    exit 1
fi
# Verify the existing HTTP challenge route without changing any HTTP vhost.
probe=coi-$(openssl rand -hex 16)
route=".well-known/acme-challenge/$probe"
root=
for dir in "/www/wwwroot/$ip" /www/server/nginx/html /www/wwwroot/default /var/www/html /usr/share/nginx/html; do
    [[ -d "$dir" && ! -L "$dir/.well-known" && ! -L "$dir/.well-known/acme-challenge" ]] || continue
    mkdir -p "$dir/.well-known/acme-challenge"
    printf %s "$probe" >"$dir/$route"
    chmod 644 "$dir/$route"
    result=$(curl --noproxy '*' -s --max-time 5 -H "Host: $ip" "http://127.0.0.1/$route" || true)
    unlink "$dir/$route"
    if [[ "$result" == "$probe" ]]; then root=$dir; break; fi
done
if [[ -z "$root" ]]; then
    echo "HTTP challenge unavailable. Current Nginx HTTP roots:"
    "$ng" -T 2>/dev/null | grep -E '^[[:space:]]*(listen[[:space:]]+80|root[[:space:]]+)' | head -25 || true
    echo 'No existing site configuration changed.'
    exit 1
fi
echo "HTTP challenge verified locally: $root"
install -d -m 700 "$base"
python3 -m venv "$base/venv"
cb="$base/venv/bin/certbot"
if [[ ! -x "$cb" ]]; then
    "$base/venv/bin/pip" install --no-cache-dir -i https://mirrors.huaweicloud.com/repository/pypi/simple/ 'certbot>=5.4' ||
    "$base/venv/bin/pip" install --no-cache-dir -i https://pypi.org/simple 'certbot>=5.4'
fi
opts=(--config-dir "$base/config" --work-dir "$base/work" --logs-dir "$base/log")
"$cb" certonly "${opts[@]}" --preferred-profile shortlived --webroot -w "$root" --ip-address "$ip" --cert-name "$ip" --keep-until-expiring
cert="$base/config/live/$ip"
test -s "$cert/fullchain.pem"
test -s "$cert/privkey.pem"
cat >"$base/site.new" <<EOF
# COI dedicated HTTPS $ip
server {
    listen 443 ssl;
    server_name $ip;
    ssl_certificate $cert/fullchain.pem;
    ssl_certificate_key $cert/privkey.pem;
    ssl_protocols TLSv1.2 TLSv1.3;
    if (\$host != "$ip") { return 404; }
    client_max_body_size 300k;
    location / {
        proxy_pass http://127.0.0.1:18787;
        proxy_set_header Host \$host;
        proxy_set_header X-Forwarded-Proto https;
        proxy_cache off;
        proxy_read_timeout 120s;
    }
}
EOF
old=0
if [[ -e "$conf" ]]; then cp "$conf" "$base/site.old"; old=1; fi
install -m 644 "$base/site.new" "$conf"
if ! "$ng" -t || ! "$ng" -s reload; then
    if (( old )); then cp "$base/site.old" "$conf"; else unlink "$conf"; fi
    echo "Restored prior configuration."
    exit 1
fi
cat >/etc/systemd/system/coi-https-renew.service <<EOF
[Unit]
Description=Renew COI IP certificate
After=network-online.target
[Service]
Type=oneshot
ExecStart=$cb renew ${opts[*]} --cert-name $ip --quiet --deploy-hook "$ng -t && $ng -s reload"
EOF
cat >/etc/systemd/system/coi-https-renew.timer <<'EOF'
[Unit]
Description=Check COI certificate twice daily
[Timer]
OnCalendar=*-*-* 02,14:30:00
RandomizedDelaySec=1200
Persistent=true
[Install]
WantedBy=timers.target
EOF
systemctl daemon-reload
systemctl enable --now coi-https-renew.timer
systemctl is-active coi-https-renew.timer
sleep 2
curl --noproxy '*' --connect-to "$ip:443:127.0.0.1:443" --max-time 10 -fsS "https://$ip/api/health"
echo
echo "Local HTTPS OK. Now test https://$ip/ externally."
