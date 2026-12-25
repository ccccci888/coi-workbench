# 在自有服务器上运行 COI Workbench

## 宝塔面板，只有公网 IPv4

以下步骤适用于 Linux、宝塔 Nginx 和 Docker Compose v2。用自己的公网 IP 替换示例中的 192.0.2.1。建议使用独立的纯静态 IP 站点。若该 IP 已有站点，不要覆盖已有业务或重复绑定，先检查站点配置。

1. 在云安全组和服务器防火墙中确认 TCP 80、443 可从外网访问。宝塔「网站」添加纯静态站点，域名填写公网 IP，根目录保留 /www/wwwroot/公网IP。保持 HTTP 验证目录可访问。不要开启全站强制跳转。
2. 将部署 ZIP 上传到 /opt 并解压，确认 /opt/coi-workbench/compose.yaml 存在。项目文件不应放进网站根目录。
3. 在宝塔终端以管理员身份运行 `bash /opt/coi-workbench/scripts/panel-ip.sh 192.0.2.1`。如果站点根目录不同，在命令末尾补充实际路径。脚本启动工作台并调用 Certbot，按提示填写邮箱、阅读并决定是否接受协议。需要能访问 Docker Hub、Debian 软件源、PyPI 和证书服务。
4. 保存原站点配置副本。在该站点的「配置文件」中，把终端输出的 Nginx 配置放入 server 大括号内。已有同名 location、证书或 443 监听时应合并，避免重复。检查配置并保存。打开 https://192.0.2.1/ 测试，不能出现证书警告。
5. 在「计划任务」新建每天运行的 Shell 脚本，填写 `bash /opt/coi-workbench/scripts/panel-renew.sh 192.0.2.1`，如有自定义根目录同样补上。手动执行一次并检查日志。[IP 证书有效期约 6 天](https://letsencrypt.org/2026/03/11/shorter-certs-certbot)，务必保持自动续期和 HTTP 验证目录可用。证书保存在 /opt/coi-certs 下，不要上传至仓库。

## 已有域名

为工作台分配一个独立子域名，将其解析到服务器。以下以 fish.example.org 为例。服务器需要 Docker Compose 和可签发 HTTPS 证书的反向代理。请使用公网专用入口，保留本地工作台和原有分析记录在个人电脑上。

在项目根目录执行以下命令，将域名替换为实际值，不带协议和路径。

```sh
export COI_PUBLIC_HOST=fish.example.org
docker compose config --quiet
docker compose up -d --build
docker compose ps
curl -fsS -H "Host: $COI_PUBLIC_HOST" http://127.0.0.1:18787/api/health
```

后续执行 Compose 命令时需保留该变量，也可以在项目根目录的 .env 中单独配置 COI_PUBLIC_HOST。工作台使用单进程和独立数据卷。容器从 Debian 安装 BLAST+，版本可能与本地实验不同，可用 `docker compose exec workbench blastn -version` 核对。

在宿主机上的宝塔、1Panel 或现有网页服务器中为该域名启用 HTTPS，反向代理根路径至 `http://127.0.0.1:18787`，保留原 Host 和 Origin，关闭页面和 API 缓存。容器化的代理需通过共享 Docker 网络访问 workbench:8000。无需开放 18787 公网端口。宿主机使用 Caddy 时，可将以下站点加入现有配置。

```caddyfile
fish.example.org {
    reverse_proxy 127.0.0.1:18787
}
```

用浏览器打开 HTTPS 首页，点击“用真实鱼类示例试跑”，确认能查看结果并导出证据包。在无痕窗口打开首页，分析记录应为空。再进入 DNA 对比，选择示例并移动短片段窗口，确认结果随之更新。

公网演示会将输入发送到服务器，请仅使用公开样本。访客通过浏览器 Cookie 区分，Cookie 有效期 24 小时。启动、访问首页或提交任务时，清理已结束且最近更新超过 24 小时的任务。此机制不保证定时销毁。需要留存的结果请及时导出。使用 `docker compose stop` 暂停服务，数据卷会保留。
