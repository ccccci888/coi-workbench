# COI Workbench · 鱼类 DNA 条形码识别与证据分析系统

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE) [![tests](https://github.com/ccccci888/coi-workbench/actions/workflows/tests.yml/badge.svg)](https://github.com/ccccci888/coi-workbench/actions/workflows/tests.yml)

把一条鱼类 COI 序列粘贴到浏览器里，查看最接近的候选鱼种、比对覆盖度和需要复核的原因。也可以选两种鱼，移动同一条序列上的窗口，观察哪些碱基能帮你区分它们。

工作台在本机运行，适合已有鱼类线粒体 COI 序列的样本复核与教学实验。默认参考库包含 **1,763 种鱼、7,285 条序列**，以澳大利亚及周边海域的海鱼为主。仓库提供示例文件和参考库，首次体验无需自行采样、下载原始数据或训练模型。

**在线演示**：<https://119.3.227.249/>（无需安装，打开即用）。

[安装与排错](docs/workbench.md) · [公网演示部署](docs/deploy.md) · [示例 FASTA](src/fishbarcode/workbench/static/fish-coi-test.fasta) · [参考库评估](docs/expanded_reference_report.md) · [实验结果](docs/coi_fragment_experiment.md)

## 快速开始

在 Windows 上安装 Python 3.12 和 NCBI BLAST+ 2.17.0。下载并解压本仓库，进入包含 `pyproject.toml` 的目录。在 PowerShell 中执行以下命令。如果尚未安装 BLAST+，可按[本地安装步骤](docs/workbench.md#安装-blast)准备程序。

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements-workbench.lock.txt
.\.venv\Scripts\python.exe -m pip install --no-deps -e .
.\.venv\Scripts\python.exe -m fishbarcode.workbench
```

打开 [本机工作台](http://127.0.0.1:8787/)，点击 **用真实鱼类示例试跑**。首次识别会自动建立本地索引。按 Ctrl+C 停止前台服务。以后也可以双击 `启动工作台.cmd` 在后台启动。

## 三种用法

| 想解决的问题 | 操作 | 可以检查的证据 |
| --- | --- | --- |
| 这段序列可能来自哪种鱼？ | 在「识别鱼类」上传 FASTA 或粘贴序列 | 首选及其他候选、相似度、查询覆盖度、物种资料 |
| 两种鱼的 COI 在哪里不同？ | 在「DNA 对比」选择中文名或学名，点击差异坐标 | 对齐位置、参考组内变化和组间固定差异 |
| 为什么标签和候选不一致？ | 展开比对证据，追加复核意见，在「分析记录」重跑或导出 | 原始标签、参考版本、命中记录和复核历史 |

## 复现一次短片段实验

打开「DNA 对比」，选择黄鳍金枪鱼与大眼金枪鱼，点击「对比 DNA」。在「短片段实验」中选择外部样本 `HQ611138.1`，将长度固定为 100 bp，依次输入下列起点并运行。

| 样本窗口 | 覆盖的参考差异位点 | 黄鳍组得分 | 大眼组得分 | 判读 |
| --- | --- | ---: | ---: | --- |
| 1–100 | 第 4 位 | 191 | 196 | 大眼金枪鱼 |
| 101–200 | 无 | 200 | 200 | 并列 |
| 401–500 | 第 400 位 | 196 | 196 | 并列 |

后两个窗口为什么都并列？第二个窗口避开了两个差异位点。第三个窗口覆盖了参考第 400 位，对齐后对应样本第 402 位。样本为 C，两组参考分别为 T 和 G，因此两组在此处均发生错配。

![工作台实际运行截图，100 bp 片段保留一个差异位点，两组得分均为 196](docs/figures/fragment-comparison.png)

## 怎样解读结果

- **全库检索**使用 BLAST+。当前默认规则在同一来源的留出集上正确识别 115/120 条库内查询，另有 5 条待确认。48 条库外查询中有 2 条被误赋值。候选名称和相似度应结合参考库覆盖范围解释。[规则与数据划分](docs/expanded_reference_report.md)
- **双物种实验**只比较所选两组。11 条 GenBank 样本生成了 1,308 个重叠窗口和 11 个全长对照。窗口共享原始序列，统计结果只描述这批样本和截取条件。[外部位点核对](docs/coi_comparison_validation.md) · [逐窗口数据](reports/coi_fragment_experiment.tsv)
- **历史模型**在 66 种鱼的实验库中提供随机森林和逻辑回归候选核验。默认扩展库使用独立校准的 BLAST 规则。[研究过程与方法选型](docs/research-history.md)

## 开发与复现

前端使用原生 HTML、CSS 和 JavaScript，后端使用 Python、FastAPI、Biopython 和 SQLite。工作台按源码目录读取资源，请保留可编辑安装方式和仓库目录结构。

| 路径 | 用途 |
| --- | --- |
| [src/fishbarcode](src/fishbarcode) | 序列处理、比对、工作台 API 和界面 |
| [app_assets](app_assets) | 两套固定参考库、参数、清单和实验模型 |
| [data/examples](data/examples) | 测试序列和外部样本 |
| [scripts](scripts) · [tests](tests) | 数据准备、结果复算和自动测试 |
| [configs](configs) · [experiments](experiments) | 研究配置与历史实验 |
| [docs](docs) · [reports](reports) | 使用说明、实验设计、数据来源和结果 |

运行 `.\.venv\Scripts\python.exe -m unittest discover -s tests -v` 执行测试。复算外部位点和短片段实验的命令见[工作台指南](docs/workbench.md#复现实验)。

识别记录和复核意见存放在本机 `var/workbench/`。导出的证据包包含原始输入和复核信息。

## 数据与图片来源

Appleyard, Sharon; Ward, Robert; Pogonoski, John; Graham, Alastair; Last, Peter; Deagle, Bruce; & Holmes, Bronwyn (2024): Marine fishes (from Australia) COI barcode reference library. v3. CSIRO. Data Collection. <https://doi.org/10.25919/8haz-aa91>.

CSIRO 参考序列和由其选取的示例采用 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。本项目进行了清洗、筛选、分组与划分。[下载与版本记录](reports/source_manifest.json)

短片段实验另用 11 条 GenBank 记录。[外部样本文件](data/examples/coi-comparison-external.fasta)中的登录号可在[来源索引](reports/coi_comparison_external_sources.json)中查阅。物种介绍和中文名称使用 FishBase 24.07 等来源，简体转换和匹配说明见[物种资料](src/fishbarcode/workbench/static/fish-profiles-expanded.json)。

内置参考照片覆盖默认参考库中的 1,394 个物种。识别结果和 DNA 对比页从本机加载 WebP 照片，并显示学名及可核实的中文名。照片来自澳大利亚生物图谱、iNaturalist、FishBase、GBIF 和 Wikimedia Commons。每张照片下方提供作者、许可和原图链接。带有 CC BY-NC 或 CC BY-NC-SA 标注的照片仅供非商业使用。FishBase 照片保留作者和「from FishBase」署名，使用归档授权的条目附逐图授权记录。 [照片清单](src/fishbarcode/workbench/static/fish-images.json) · [FishBase 逐图授权档案](https://doi.org/10.5281/zenodo.22739608)

另有 185 个物种提供联网查看的图片入口，其中 154 个来自 FishBase，31 个来自澳大利亚生物图谱或 Wikimedia Commons。默认库的 1,763 个物种中，共 1,579 个有本地照片或图片入口。 [FishBase 24.07 数据](https://source.coop/cboettig/fishbase) · [其他图片来源清单](src/fishbarcode/workbench/static/fish-photo-sources.json)

增补 iNaturalist 照片时，可运行 `python scripts/prepare_fish_photos.py var/qa/inat-fish-photos --limit 120`（需要 Pillow）。添加 `--all-species` 可将暂缺中文名的参考物种纳入筛选。脚本将候选照片和来源记录写入暂存目录。核对照片主体、学名与许可后，将通过的文件和清单条目加入工作台。

## 许可证

- **代码**（`src/`、`scripts/`、`tests/`、`experiments/`、`configs/` 等）采用 [MIT License](LICENSE)，版权归 ccccci888 所有。
- **参考序列及其派生示例数据**（`app_assets/`、`data/examples/`、`reports/source_manifest.json` 等）沿用 CSIRO 的 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 许可，使用时请保留「数据与图片来源」中的署名。MIT License 不覆盖这些数据。
- **物种照片**（`src/fishbarcode/workbench/static/fish-images/`）不适用 MIT；每张照片按其原许可分发，作者、许可与来源见 [fish-images.json](src/fishbarcode/workbench/static/fish-images.json)。标注 CC BY-NC 或 CC BY-NC-SA 的照片仅限非商业使用。
- 其余第三方依赖与外部工具遵循各自的许可。
