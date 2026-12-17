# RiceNova v3

在同一个内网工作台查水稻基因的文献证据、核对 BED 定义、筛选模拟材料、查看单份测序报告。Python 3.9+ 标准库提供 CLI 和 HTTP 服务，浏览器直接加载 HTML、CSS、原生 JavaScript 和内联 SVG。无需数据库、Node、npm、外部字体或在线服务。应用没有登录或访问认证，请仅在受信网络使用。

## 克隆后直接启动

本地演示只需 Python 3.9 或更新版本，无需安装第三方 Python 包、生成模拟数据或另外下载知识表。

```sh
git clone https://github.com/RGGMB-haozhenWang/RiceNova.git
cd RiceNova
python3 cli.py serve --host 127.0.0.1 --port 8650
```

打开 [本机工作台](http://127.0.0.1:8650/)。macOS 和 Linux 也可在仓库根目录运行 `./deploy/start_local.sh`。若端口已占用，可改用 `python3 cli.py serve --host 127.0.0.1 --port 8651`，并打开相同端口。按 Ctrl+C 停止服务。

- 仓库包含 [V2.1 知识表](data/v21_kb/manifest.json)、[261209QTNs 位点和单倍型定义](261209QTNs/manifest.json) 及 [Core37 补充表](data/ricenova_qtg_qtn_core37_msu7_en.manifest.json)。
- [mock_private](data/mock_private/dataset_manifest.json) 为固定种子生成的 120 份模拟材料。运行 `python3 cli.py generate-mock` 可核对这批文件。模拟面板仅供演示。
- 真实样本、原始测序文件和个人体检记录不随仓库分发。请将个人输入保存在仓库外，运行状态默认写入已忽略的 `private/`。不要用个人数据覆盖已跟踪的模拟文件。
- 直接从 BAM 分型另需 samtools、bcftools、已建索引的 BAM 和相应的 MSU7 参考序列。可选模型与内网服务配置见[部署手册](deploy/DEPLOY.md)。

## 四个入口

- **对话查询** 支持文献、BED、模拟表型、已检材料、双亲和多基因筛选。右上角可选 Qwen。默认离线，模型只能从核验过的措辞中选择，回答下方可展开事实记录。
- **基因与证据** 支持基因、MSU/RAP 编号、性状、DOI 和层级筛选。基因卡列出精确位点、标记状态、对照、方向、育种判断、情境和待核问题。模拟表型面板按等位型展示箱线和散点。对照品种的线与区间取自所选亲本该性状的值，默认上下各 5%，切换亚群仍保留该对照。Welch 均值差与双侧 p 值始终相对当前亚群 REF 组。
- **育种查表** 可选 1–4 个基因及各自目标等位型，按材料编号限制群体。分母为该基因判齐的材料数，联合分母要求全部目标判齐。各亚群同时列出总数和 E0，分母为零时不计算频率。双亲比较允许选不同来源的两份报告，跨面板或版本仅并列展示。粘贴或上传 UTF-8 TSV/CSV 可检查六列表并下载标准化 TSV。
- **材料体检** 分开显示 BAM、预调用 TSV 和模拟报告。可筛选 ALT、PAV、单倍型及 E0，导出 MD、TSV、JSON 或打印。自定义输入使用模拟面板的位点编号，仅本次计算。

## 两套独立证据

[V2.1 清单](data/v21_kb/manifest.json) 记录 2026-12-16 源路径、字节数、SHA-256、列名和计数。4,013 条 17 列先验中有 3 个 Function 字段含换行。读取时按 TSV 引号规则解析，在内存中替换换行。单倍型效应和效应量表各 2,137 条，同一证据不可重复计数。有记录不等于有定量效应。

| 文献层级 | 基因数 | 含义 |
|---|---:|---|
| T1 | 92 | DNA 定义和相应效应证据 |
| T2 | 192 | DNA 已定义，效应待核 |
| T3 | 265 | 自然变异线索，定义不全 |
| T4 | 658 | 功能扰动 |

1,207 个基因按登记的 MSU 或 RAP 编号关联 261209QTNs 的 158 个基因。符号只作查询别名，重名时使用编号。OsNPF6.1 为 T1，当前 BED 未收录。DNR1 为 T2，有精确区间。两个例子都不能据此判断一份材料的携带状态。

[MSU7 清单](261209QTNs/manifest.json) 记录 830 个 FASTA 已核验位点，含 789 个 SNP、32 个 InDel 和 9 个 PAV。应用校验发布文件哈希、跨表行对应与完整 REF 长度，沿用清单的 FASTA 核验。TXT 坐标从 1 起算，BED 使用零基半开区间，start = pos − 1，end − start = len(REF_full)。缩写长序列按标注完整长度核验。另有 111 个单倍型定义，按 26 个区块判型。Core37 补充区间不计入精确位点。

| 个体分型 | 来源 | 含义 |
|---|---|---|
| E1 Causal | G_direct | 定义中的目标事件直接判型，保留测量方法 |
| E2 Locus / Tag | G_chip | 模拟面板登记的位点或标签 |
| E3 Haplotype | G_projected | 多位点单倍型推断 |
| E0 Unresolved | unknown | 缺测、质控失败、组分缺失、相位或定义未解决 |

材料分型不改变文献层级。E1 不单独证明因果关系或独立实验验证。模拟面板有 6 个基因、120 份材料和 8 个命名亲本。模拟差异不代表真实育种增益。观测表保留原始分型，缺少质控信息时不升级为正式分型。表头为编号、性状、基因、染色体、基因型、表现型（兼容表型），允许位点、试验编号及附加列。

## 命令与质控

```sh
python3 cli.py kb-query --gene DNR1
python3 cli.py kb-query --gene OsNPF6.1 --json
python3 cli.py parent-report --sample RN-P01 --format md
python3 cli.py stack --target GS3=GS3-A --target GW5=GW5-Del1212
python3 cli.py parse-table observations.csv --format tsv
python3 cli.py bam-check --sample-id P01 --from-calls-tsv calls.tsv --state-dir private
python3 -m unittest discover -s tests -v
```

预调用 TSV 必填列为 chrom、pos_1based、gt、dp、gq，可加 ref、alt、body_dp、flank_dp、mapq20_body_dp、softclip_frac。染色体写 Chr1 至 Chr12。每坐标一行，多个 ALT 共用锚点时须明确目标 ALT。SNP 和短 InDel 要求 DP ≥ 8、GQ ≥ 20，只有明确通过质控的 0/0 或 0|0 支持参考型。缺行、./. 和 NA 保持未知。多个杂合位点无法定相时单倍型保持 E0。

简单缺失型 PAV（净缺失 ≥ 50 bp）按去掉锚点的缺失区与两侧各 500 bp 的平均深度比判定，BAM 读取要求 MAPQ ≥ 20。预调用的 body_dp 和 flank_dp 应已按同一条件过滤，离线模式无法复查原始读段。侧翼平均深度至少 8，比值 ≤ 0.15 支持缺失，≥ 0.70 且区内深度至少 8 支持保留，0.30–0.65 标记杂合待复核，其他情况未定。另给 GT 时还要通过质控且与深度判定一致。插入及复杂 PAV 仅提示复核。

## 接口

所有 HTTP 路由共用 server.dispatch_request。GET /api/health 查看版本、分母、工具及已检记录数。GET /api/v21/summary、/api/v21/search、/api/v21/gene/DNR1 查询文献与定义。检索参数为 q、evidence_tier、has_bam_bed、vclass、limit、offset。使用 exact_bed_only 限定已核验位点。/api/kb 提供原定义，/api/kb/download/ 后接清单中的文件名或下载键。/api/genes、/api/accessions、/api/report 和 /api/export 对应模拟面板。/api/bam-checks 列出实测及预调用快照。

POST /api/breeder/stack 接收 JSON，例如 `{"targets":[{"gene":"GS3","allele":"GS3-A"}],"sample_ids":["RN-P01","RN-P03"]}`。省略 sample_ids 使用全群体。POST /api/breeder/parse-table 接收 text 字段，加 ?format=tsv 直接下载。POST /api/report/custom 接收 sample_id、name 和 site_calls。POST /api/chat 使用 query 字段。POST /api/llm/ping 测试可选模型连接。
