# RiceNova v3 内网部署

无登录、无访问认证。能访问服务的人可以下载完整材料报告，包括样本信息和服务器输入路径。仅绑定受信内网或使用本机回环地址加内网反向代理。不要把应用目录或状态目录设置为静态网站根目录。

## 一次同步

GitHub 版已包含运行所需的知识表和 120 份模拟材料。首次本机启动见 [README](../README.md)。下列步骤用于把应用部署到受信内网。

目标机预先创建可供部署账号写入的 /srv/ricenova/app。首次部署使用空目录。升级时先停止旧服务和导入程序，独立保存旧版本及历史数据，再切换到干净的应用目录。v3 只读取 JSON 和 Markdown 快照。下列命令从本机 RiceNova 根目录运行，替换目标主机。保留相对目录，排除本机状态、缓存和系统文件。

```sh
rsync -rltpR --exclude='__pycache__' --exclude='.*' \
  ./engine ./web ./deploy ./tests ./server.py ./cli.py ./README.md \
  ./data/v21_kb ./data/mock_private ./data/ricenova_qtg_qtn_core37_msu7_en.* \
  ./261209QTNs user@server:/srv/ricenova/app/
```

Python 3.9+ 即可运行网页、查表和预调用模式，无 Node、npm 或数据库。生产模式若可导入 waitress 就使用它，否则自动回退到标准库 ThreadingHTTPServer。直接读取 BAM 另需 PATH 中可用的 samtools 与 bcftools。运行服务的账号只需读取应用及数据。临时目录和状态目录须可写。

上面的 `./web` 会递归同步 `web/assets/` 的四张 SVG。反向代理须将 `/assets/` 一并转发给 RiceNova。服务只提供下列四个图件，响应类型应为 `image/svg+xml; charset=utf-8`。启动后可在目标机核验。

```sh
for asset in logo hero-rice-genome evidence-architecture empty-bam; do
  curl -fsS -o /dev/null -w "$asset %{http_code} %{content_type}\n" \
    "http://127.0.0.1:8650/assets/$asset.svg"
done
```

## Linux 启动

```sh
cd /srv/ricenova/app
python3 --version
bash -n deploy/start_local.sh
python3 -B -m unittest discover -s tests -v
id ricenova >/dev/null 2>&1 || sudo useradd --system --user-group --home-dir /srv/ricenova --shell /usr/sbin/nologin ricenova
sudo install -d -m 700 -o ricenova -g ricenova /srv/ricenova/private
sudo install -m 644 deploy/ricenova.service /etc/systemd/system/
sudo systemctl daemon-reload
sudo systemctl enable --now ricenova
curl -fsS http://127.0.0.1:8650/api/health
```

检查 storage 为 flat_files、v21_genes 为 1207、v21_tiers 依次为 92、192、265、658、kb_genes 为 158、kb_sites 为 830。新状态目录的 bam_checks_count 应为 0。BAM 导入前确认两个工具的 available 字段为 true。故障时查看 `journalctl -u ricenova -n 50`。模板 [ricenova.service](ricenova.service) 绑定回环地址。按需修改 [nginx.conf.example](nginx.conf.example) 中的内网地址和域名后安装到 Nginx 的 conf.d，运行 `sudo nginx -t && sudo systemctl reload nginx`。

[启动脚本](start_local.sh) 支持 RICENOVA_HOST、RICENOVA_PORT、RICENOVA_DATA_DIR、RICENOVA_KB_DIR、RICENOVA_V21_DIR、RICENOVA_STATE_DIR、RICENOVA_PRODUCTION 和 RICENOVA_LLM_URL。可在 /etc/ricenova.env 覆盖。更换状态目录时同步调整服务的 ReadWritePaths 和导入命令。可选 Qwen 默认仅限回环地址，服务端可显式配置额外地址。选择 Qwen 会向该地址发送问题和事实包，默认本地引擎不发送。

## 导入与备份

服务端使用单样本、已排序且带索引的 BAM 及未压缩 MSU7 FASTA 与 .fai。离线 TSV 格式和判定边界见 [README](../README.md)。Web 无写入实测目录的入口。

```sh
cd /srv/ricenova/app
sudo -u ricenova python3 -B cli.py bam-check --sample-id P01 --name Parent01 \
  --bam /srv/input/P01.bam --reference /srv/input/MSU7.fa \
  --state-dir /srv/ricenova/private --kb-dir /srv/ricenova/app/261209QTNs
curl -fsS http://127.0.0.1:8650/api/bam-checks
```

在「材料体检」刷新报告。每次检查在 `<state_dir>/bam_checks/` 先原子发布 `<check_id>.md`，再原子发布 `<check_id>.json` 作为完成标记，使用同目录临时文件及本地文件系统硬链接。两份文件均存在才列入历史。新检查保留旧记录。按检查 ID 取指定快照，按材料编号或名称取最新快照。检查中断后孤立的 Markdown 不作为完成记录。备份或迁移时暂停导入，成对复制整个 bam_checks 目录并核对哈希与计数。恢复后刷新页面即可。命令行默认状态目录为应用下的 private，systemd 模板使用独立的 /srv/ricenova/private。
