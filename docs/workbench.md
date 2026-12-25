# COI Workbench 使用指南

从[仓库首页](../README.md)进入项目根目录。以下命令使用 Windows PowerShell 和 Python 3.12，所有路径都相对于包含 `pyproject.toml` 的目录。

## 安装 Python 依赖

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements-workbench.lock.txt
.\.venv\Scripts\python.exe -m pip install --no-deps -e .
```

如果没有 `py` 命令，先用 `python --version` 确认当前为 Python 3.12，再用 `python -m venv .venv` 创建环境。保留仓库中的 `app_assets/`、`data/examples/` 和前端静态文件。工作台的资源路径相对于源码定位，安装后请勿移动目录。

## 安装 BLAST

如果终端能执行 `blastn -version` 和 `makeblastdb -version`，可以直接启动。项目验证使用 BLAST+ 2.17.0。Windows x64 用户也可将 NCBI 的便携版解压到项目内，以下命令会下载压缩包和上游校验文件。

```powershell
$blastBase = 'https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/2.17.0/ncbi-blast-2.17.0+-x64-win64.tar.gz'
$blastArchive = 'tools/downloads/ncbi-blast-2.17.0-win64.tar.gz'
.\.venv\Scripts\python.exe scripts/fetch_source.py $blastBase $blastArchive
.\.venv\Scripts\python.exe scripts/fetch_source.py "$blastBase.md5" "$blastArchive.md5"
.\.venv\Scripts\python.exe scripts/install_blast.py
.\tools\blast\bin\blastn.exe -version
.\tools\blast\bin\makeblastdb.exe -version
```

下载脚本会拒绝覆盖已有文件。两个文件都已下载时，可以直接执行安装脚本。手动安装时保留配套 DLL，将两个程序放入 `tools/blast/bin/` 或配置到 PATH。

## 启动与停止

```powershell
.\.venv\Scripts\python.exe -m fishbarcode.workbench
```

打开 [工作台](http://127.0.0.1:8787/)。[健康检查](http://127.0.0.1:8787/api/health) 应返回 `status` 为 `ok`，默认库为 `coi-expanded-v1`。首次提交真实查询时才会调用 BLAST+。按 Ctrl+C 停止前台进程。

双击根目录的 `启动工作台.cmd` 会检查默认端口并在需要时后台启动服务。按终端显示的地址打开浏览器，关闭窗口后服务仍可运行。日志保存在 `var/workbench/logs/`。如需停止，核对启动时输出的进程号，在任务管理器的「详细信息」中结束对应进程。

## 第一次识别

1. 在「识别鱼类」点击「下载示例 FASTA（5 条）」，将文件拖回上传区，再点「识别鱼类」。也可以切到「粘贴序列」，粘贴 FASTA 或单条碱基序列。
2. 等待结果出现，选择一条样本，查看候选证据、序列比对和复核提示。输入的 `species=Genus_species` 标签用于提示名称冲突，保留在记录中。
3. 如需复核，填写复核人、结论和依据。重新打开「分析记录」可查看历史、导出证据包或按原快照重新运行。新任务独立保存，旧意见留在原任务。

每次支持 1–100 条记录，文件最多 256,000 字节。每条序列为 50–1,000 bp，允许 IUPAC DNA 字符，模糊碱基占比上限为 5%。FASTA 首行以 `>` 开始，首个空白之前的标识在同一文件内必须唯一。输入应为鱼类 COI 序列，程序只检查格式与质量，无法确认基因来源。

### 两套参考库

| 入口 | 主方法 | 相似度和覆盖度下限 | 自动判定的长度范围 |
| --- | --- | --- | --- |
| 默认扩展库（1,763 种） | BLAST | 99% 和 90% | 500–749 bp |
| 高级设置中的实验库（66 种） | BLAST，可切换模型 | BLAST 为 95% 和 80% | 100–708 bp |

两套库在无命中、跨物种最高分并列、超出已评估长度范围或模糊碱基超过 1% 时均会保留待确认。即使有候选结果，原始标签冲突等情况仍会提示复核。相似度表示比对区域内的匹配程度，不能解释为物种判定正确的概率。

### 示例文件的预期结果

下表对应[五条查询文件](../src/fishbarcode/workbench/static/fish-coi-test.fasta)与默认库。文件取自 CSIRO 数据，替换了展示编号并重新换行。首页「用真实鱼类示例试跑」会另行提交内置的三条记录。

| 文件内编号 | 上游记录 | 参考结果 |
| --- | --- | --- |
| `sample_01` | `FOAF139-07` | *Carcharhinus melanopterus*，附参考照片 |
| `sample_02` | `FOAC034-05` | *Lutjanus sebae*，附参考照片 |
| `sample_03` | `FOAH684-08` | *Siganus fuscescens*，附参考照片 |
| `sample_04` | `FOA069-04` | 蒂氏真鲨 *Carcharhinus tilstoni*，附参考照片 |
| `sample_05` | `FOA169-04` | 参考库未收录该物种，保留待确认 |

## DNA 对比与短片段实验

在「DNA 对比」选择两种鱼，点击「对比 DNA」。这里使用默认库。点击差异坐标可定位到对齐图，固定差异指当前各参考组内部都一致且两组之间不同的碱基。

选黄鳍金枪鱼与大眼金枪鱼，再选外部样本 `HQ611138.1`，输入起点 401、长度 100 并点击「运行片段实验」。预期覆盖一个差异位点，两个得分均为 196。改用起点 1，可看到大眼组得分更高。[三组窗口与截图](../README.md#复现一次短片段实验)

起点从 1 开始，结束位置不能超出样本。每组取覆盖片段至少 90% 的最高分，任一组没有合格比对时显示覆盖不足。选用本地参考作样本时，评分会移除该条记录。记录实验时请注明样本编号、两种鱼的顺序、起点和长度，以区分样本坐标与参考坐标。

## 复现实验

在根目录运行以下命令，将本次输出单独保存到 `var/reproduce/`。

```powershell
New-Item -ItemType Directory -Force var/reproduce
.\.venv\Scripts\python.exe scripts/validate_coi_comparison.py --output var/reproduce/comparison.json
.\.venv\Scripts\python.exe scripts/validate_coi_fragments.py --output-dir var/reproduce
.\.venv\Scripts\python.exe -m unittest discover -s tests -v
```

预期两组参考差异位点数分别为 85 和 2。短片段脚本输出 1,319 条评估记录，含 11 个全长对照。可分别对照[网页位点数据](../src/fishbarcode/workbench/static/comparison-validation.json)和[逐窗口结果](../reports/coi_fragment_experiment.tsv)。从原始资料重新划分参考库另见[扩库记录](expanded_reference_report.md)。

## 常见问题

| 现象 | 处理方式 |
| --- | --- |
| 网页无法打开 | 先在前台启动并检查报错。端口冲突时在启动命令末尾加 `--port 8788`，浏览器也改用 8788。 |
| 界面正常，识别失败 | 核对两个 BLAST 程序版本、DLL 和本机临时目录写入权限。 |
| 提示资源校验失败 | 从同一版本恢复完整的 `app_assets/`，保留仓库的 `.gitattributes`，避免编辑器转换换行。 |
| 相似度很高仍待确认 | 查看查询覆盖度、长度、模糊碱基和并列提示。研究短序列时可以进入双物种实验。 |
| 只有鱼名，没有本地照片 | 可用的外部图库需要联网，部分物种暂无已核实照片。图片不参与序列打分。 |

全新检出时，测试套件中的 3 项检查会因缺少清洗数据、开发集划分和第三阶段校准案例而跳过。当前版本共有 49 项测试，干净检出时预期 46 项通过、3 项跳过。复现这三项所需的文件生成步骤见[早期实验记录](research-history.md)。

## 数据与实现

| 内容 | 位置或实现 |
|---|---|
| 界面 | `src/fishbarcode/workbench/static/`，原生 HTML/CSS/JavaScript，无构建依赖 |
| API | FastAPI，`api.py`；同源写入、可信本机 Host、请求大小限制 |
| 任务 | 单工作线程，最多 8 个排队或运行任务；阶段进度，不显示虚构百分比 |
| 运行目录 | `var/workbench/`：SQLite、独立任务文件、参考库及 BLAST 数据库 |
| 故障恢复 | 重启标记中断任务为失败，恢复尚未开始的任务；失败任务可重跑 |
| 人工复核 | SQLite 外键及追加式记录，数据库触发器拒绝更新与删除复核行 |
| 固定资源 | `app_assets/coi-expanded-v1/`：7,285 条序列、1,763 种、规则和数据许可。`app_assets/coi-r66-v1/`：264 条序列、66 种、规则和两个冻结模型。 |
| 模型推理 | 六项特征与已有实验一致；随机森林推理使用单线程固定加和顺序 |

资源 SHA-256 校验用于发现版本混用或文件改变，不提供第三方签名。训练模型是本项目生成的受信任 joblib 文件，系统不接受模型上传。

任务 ID 使用 UUID，用户序列 ID 映射为内部 q000001 等标识后才传给 BLAST，原标识与映射保留在结果中。用户文字展示经过 HTML 转义；CSV 文本单元格对公式开头做转义。运行数据不会上传到外部服务，`var/` 已加入忽略提交规则。SQLite 和本机文件仍由机器所有者管理，追加式记录不等于防篡改审计系统。

## 证据包与重跑

ZIP 包含原始和规范化 FASTA、结果与标识映射、BLAST 原始命中、规则/参考库/模型快照、复核历史、CSV 汇总及 SHA256SUMS.json。机器结果与人工复核分开保存。

解压自己导出的包后，从项目根目录运行：

```powershell
.\.venv\Scripts\python.exe scripts/replay_workbench_bundle.py 解压目录 --output 新的输出目录
```

输出目录必须不存在。脚本核验包内文件，重新构库并运行 BLAST 与模型，比较逐序列输出。不要求任务 ID、时间及检索耗时一致。需要保留本项目源码、对应依赖和 BLAST；ZIP 不是独立可执行程序。joblib 基于 pickle，仅重跑自己信任的导出，切勿载入来历不明的模型包。

## 浏览器验收

运行工作台后，开发者可在装有 Edge 和 Node.js 的环境中执行以下命令。验收会向本机服务写入测试任务及复核记录，建议使用单独的项目副本。

```powershell
npm.cmd install --no-save --package-lock=false playwright-core@1.58.2
node scripts/workbench_browser_smoke.mjs
```

历史验收脚本 `scripts/workbench_acceptance.py` 依赖本机早期研究产物。日常使用只需上述 Python 环境和 BLAST+。
