# 方法探索与早期实验记录

以下按实验阶段保留当时的参考库、测评范围和命令。复现历史实验请使用单独的工作目录，部分脚本会重写报告。当前版本的安装与示例见[工作台指南](workbench.md)，默认规则见[扩展参考库报告](expanded_reference_report.md)。

## 数据与实际进展

源数据为CSIRO DS-AUSDDP第3版，DOI：<https://doi.org/10.25919/8haz-aa91>，数据许可CC BY 4.0。下载脚本固定版本和源文件SHA-256。

- 原始FASTA、标本表均为9,767条记录。
- 清洗接受8,059条、1,821种；隔离23组跨物种精确序列冲突。
- 开发子集包含100种，其中80种构成参考物种；开发与最终测试各留出10个不同未知物种。
- 已知开发集80/80匹配正确；未知开发集52/52仍被强制Top-1分配到库内物种，表明基线需要保留判断机制。
- 这些是便利子集上的开发结果。最终测试集尚未运行，不能作为全鱼类识别准确率。

详细数字、清洗条件、选择偏差和限制见 [第一阶段报告](第一阶段数据验证报告.md)。

第二阶段固定同一参考库，从132条原始开发样本得到1,320条完整/模拟查询。按物种分为720条校准、600条内部验证，最终测试集未评估。

| 内部验证方法 | 已知正确分配率 | 未知错误分配率（物种宏平均） |
|---|---:|---:|
| 强制Top-1 | 99.25% | 100.00% |
| 固定阈值 | 98.25% | 29.88% |
| 增加分数差距、长度分组 | 98.25% | 29.88% |

未知验证仅4种，其中2种与库内物种同属；600条衍生查询不等于600个独立生物样本。
三种阈值策略调参后得到相同决策。固定阈值在校准集表现完美，在内部验证的近缘未知物种上仍明显失效，不能将当前95%阈值推广为普适物种边界。
方法、失败案例与图表见 [第二阶段报告](第二阶段策略验证报告.md)。

第三阶段修复了最高分跨物种并列时任意确定物种的输出问题：在同一批已查看的600条查询回放中，已知错误从3条变为0条，已知正确保持393条；未知错误仍为38/200条（物种宏平均29.88%）。新增100条校准物种移除模拟没有带来阈值改进。
这是探索性回放，不能写作独立验证或解决了未知识别。并列候选的共同属只作为审查证据。
数据构造、代价和限制见 [第三阶段报告](第三阶段并列保护与难例校准报告.md)。

## 监督模型与新物种开发验证

在小样本学习试验后，固定了新的180物种、90属面板，排除旧实验涉及的全部属。查询按属分开校准和验证，各1200条衍生查询；校准另有600条物种移除模拟。实际训练3个逻辑回归和2个随机森林，执行15次属分组交叉验证，全部模型和阈值保存后才评分新验证。

新验证有60个已知、30个未知物种，来自120个查询来源组。普通随机森林已知正确561/600、未知误接收53/600；加入局部特征后为560/600和53/600，局部特征增益未复现。所有方法仍容易误认同属近缘未知物种，不能宣称创新已成功。旧最终测试仍保留，实验模型尚未接入产品。

完整对照、预先声明的主要比较、属簇bootstrap和错误分析见 [新物种开发验证报告](fresh_development_report.md)；可审阅摘要见 [实际结果JSON](../reports/fresh_development_summary.json)。实验依赖使用 `requirements-experiments.lock.txt`，执行步骤见报告。已有33项单元测试、本轮30项审计通过。

## 参考种内变化与区分位点研究

进一步实现了10项查询覆盖区域的参考证据特征，并在另70个未使用物种、40个新属上验证。6个模型及阈值先冻结，再对新1000条衍生查询评分。完整证据逻辑回归相对基础逻辑回归将未知误接收由134/600降到95/600，已知正确由394/400变为393/400；改善分布于7个未知物种。

预先指定主要比较的平衡效用提升3.125个百分点，配对属簇bootstrap 95%区间为[0.999, 5.417]个百分点。加入区分位点的消融也有正向增量，但完整证据与旧局部特征逻辑回归效用相同，尚未超过固定规则和基础随机森林。不能宣称算法创新或整体领先；仅两个参考组和同一数据来源仍限制结论。

方法、文献边界、完整对照、独立新查询划分与35项审计见 [参考证据研究报告](reference_evidence_report.md)，实际数字见 [摘要JSON](../reports/reference_evidence_summary.json)。旧最终测试仍未使用，未开发产品界面。

## 参考数量的配对研究

固定相同查询、嵌套参考及共同校准约束，比较每物种2组与4组独立参考。保留36个参考较丰富的校准已知物种，另选60个新验证物种、40个新属；新验证900条查询来自90个来源组。两套参考库分别真实检索，8个模型和阈值全部冻结后评分。

基础随机森林在两种参考规模下已知正确均为289/300，未知误接收由83/600降为73/600，预先声明主要比较的平衡效用提高0.833个百分点，配对属簇bootstrap 95%区间为[0.167, 1.667]个百分点。证据逻辑回归反而由78/600增至107/600个未知误接收；参考证据对库组成敏感，收益尚不稳定。

这是同一集合中一次固定嵌套参考抽样，不是总体数量效应或外部验证。完整12臂、负结果、配对特征变化和42项审计见 [参考覆盖研究报告](reference_coverage_report.md)，实际数字见 [摘要JSON](../reports/reference_coverage_summary.json)。既有33项单元测试通过，旧最终测试仍保留，未开发产品界面。

## 冻结模型的跨来源验证

按事先固定的96物种名单从GenBank取得1,925条记录，经发表/来源核查、原CSIRO登录号与标本排除、两向完全序列/包含排重，以及物种与研究数量限制，留下73条天然COI序列。覆盖27个已知、12个未知物种和32个属，全部模型及阈值沿用上一轮，不重新训练或调参。

4参考基础随机森林已知正确45/55、已知错分1条，未知误接收2/18；固定规则为46/55、已知错分1条，未知同为2/18。8个学习模型在该小样本上的分配决定相同，2到4参考的内部收益未在这里复现。主要比较的物种宏平均平衡效用差为-1.852个百分点，属簇95%区间[-5.556, 0.000]。不能宣称学习模型优于固定规则，也不能由相同决定推断模型总体等价。

严格筛选得到的是不同来源的新观察序列变体便利子集，含发表和地理覆盖偏差，不是所有鱼类识别的代表性准确率。完整12臂、错误案例、指标分母和32项审计见 [跨来源验证报告](external_validation_report.md)，实际结果见 [摘要JSON](../reports/external_validation_summary.json)，73条公开登录号与引文见 [来源索引](../reports/external_validation_sources.tsv)。既有33项单元测试通过，原最终测试仍保留，未开发产品界面。

## 成熟方法选型与后续产品主线

已实际运行VSEARCH-SINTAX及MAFFT＋IQ-TREE＋EPA-ng＋Gappa，使用相同264条参考、960条校准、900条开发回放和73条外部回放。后两批数据已在此前查看，本轮是方法选型回放，不是新的独立确认。高级方法提高部分已知覆盖，但在当前未知拒绝目标下没有稳定超过BLAST规则。

主引擎选用BLAST+及绑定参考快照的并列保护策略；树放置保留为可选复核，不自动覆盖主结果。配置见 [选型配置](../configs/selected_method.json)，可直接供现有apply-policy命令使用的包见 [选定策略](../reports/selected_method_policy.json)。新策略已经通过73条既有查询的CLI端到端核查，逐条决定一致。

产品贡献聚焦单条序列证据链、冲突复核和参考库版本/结果复现；本地首版已经实现，工程验收另见 [工作台验收记录](workbench_acceptance.md)，仍未证明能够提高生物学识别准确率。文献依据和成熟方法对照见 [方法选型与产品创新路线](mature_method_selection.md)。该阶段33项单元测试与29项审计通过；原最终测试仍保留。

## 从原始数据复现早期实验（Windows）

需要Python 3.11以上，建议3.12。以下命令在项目根目录的PowerShell执行。

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.lock.txt
.\.venv\Scripts\python.exe -m pip install --no-deps --no-build-isolation -e .
.\.venv\Scripts\python.exe scripts/download_dataset.py
```

下载NCBI官方Windows便携版BLAST，仅解压项目需要的可执行文件和DLL，不修改系统安装。

```powershell
.\.venv\Scripts\python.exe scripts/fetch_source.py https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/2.17.0/ncbi-blast-2.17.0+-x64-win64.tar.gz tools/downloads/ncbi-blast-2.17.0-win64.tar.gz
.\.venv\Scripts\python.exe scripts/fetch_source.py https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/2.17.0/ncbi-blast-2.17.0+-x64-win64.tar.gz.md5 tools/downloads/ncbi-blast-2.17.0-win64.tar.gz.md5
.\.venv\Scripts\python.exe scripts/install_blast.py
```

已有相同源文件时无需重下；`download_dataset.py` 会核对已存在数据的SHA-256。通用 `fetch_source.py` 为保护快照会拒绝覆盖目标文件。

```powershell
.\.venv\Scripts\python.exe -m fishbarcode.cli audit
.\.venv\Scripts\python.exe -m fishbarcode.cli split
.\.venv\Scripts\python.exe -m fishbarcode.cli build-db
.\.venv\Scripts\python.exe -m fishbarcode.cli smoke
.\.venv\Scripts\python.exe scripts/check_stage1.py
.\.venv\Scripts\python.exe scripts/verify_blast_integration.py
.\.venv\Scripts\python.exe scripts/write_stage1_report.py
.\.venv\Scripts\python.exe -m fishbarcode.cli identify --query data/examples/known_query.fasta --output artifacts/demo
```

`smoke`只运行开发集合。`identify`将命中表、带比对详情的候选结果和工具版本/参数写入输出目录。
最终测试集合在`data/splits/test_known`和`data/splits/test_unknown`，应保留到方法和参数固定后再使用。
Windows受限容器中的虚拟临时目录可能不兼容NCBI工具；本机验证使用普通用户临时目录，不需要启动Docker。
Linux可将BLAST+的`blastn`和`makeblastdb`加入PATH，或用`--tool-dir`指定；本阶段未在Linux上验证。

## 第二阶段实验与规则应用

安装可选绘图依赖，然后执行：

```powershell
.\.venv\Scripts\python.exe -m pip install -r requirements-analysis.lock.txt
.\.venv\Scripts\python.exe -m fishbarcode.cli stage2-prepare
.\.venv\Scripts\python.exe -m fishbarcode.cli stage2-search
.\.venv\Scripts\python.exe -m fishbarcode.cli stage2-analyze
.\.venv\Scripts\python.exe scripts/check_stage2.py
.\.venv\Scripts\python.exe scripts/write_stage2_report.py
```

协议文件为 `configs/stage2_protocol.json`。同一原始样本所有片段留在同一侧，校准与验证物种也不重叠。
生成文件和检索结果用SHA-256保护；相同输入重复执行会复用检索缓存，改变协议或输入需使用新的输出目录。
`stage2-analyze`只用校准物种拟合阈值，内部验证用于比较；同一次BLAST结果被所有策略共享。

已有检索结果可应用冻结规则，示例使用第一阶段端到端检查产生的结果目录：

```powershell
.\.venv\Scripts\python.exe -m fishbarcode.cli apply-policy --search artifacts/integration_check/results --method fixed --output artifacts/example_decisions.json
```

规则绑定参考序列与元数据哈希，超出开发评估长度范围会保留判断。`review_required`表示需要复核，不表示确认新物种；本阶段未提供校准概率或已验证的属级回退。

## 第三阶段：近缘模拟与并列保护

```powershell
.\.venv\Scripts\python.exe -m fishbarcode.cli stage3-prepare
.\.venv\Scripts\python.exe -m fishbarcode.cli stage3-analyze
.\.venv\Scripts\python.exe scripts/check_stage3.py
.\.venv\Scripts\python.exe scripts/write_stage3_report.py
.\.venv\Scripts\python.exe scripts/verify_stage3_integration.py
.\.venv\Scripts\python.exe scripts/write_stage3_report.py
```

`stage3-prepare`从校准集合的10个物种生成100条“移除本物种全部参考命中”的模拟，读取完整的原始命中池，不使用前10项展示列表。它保留原数据库的检索过滤，不等同于重新建库；也不增加独立生物样本。
协议在 `configs/stage3_protocol.json`。校准保留率约束和各类权重在拟合前固定，旧验证回放明确标为探索性。

可用以下命令运行真实来源的歧义短片段，并应用第三阶段默认保护规则：

```powershell
.\.venv\Scripts\python.exe -m fishbarcode.cli identify --query data/examples/ambiguous_query.fasta --output artifacts/stage3/ambiguity_demo
.\.venv\Scripts\python.exe -m fishbarcode.cli apply-policy --search artifacts/stage3/ambiguity_demo --policy reports/stage3_policies.json --output artifacts/stage3/ambiguity_demo/decisions.json
```

预期：不确定物种，保留Squalus albifrons与Squalus edmundsi两个候选；共同属Squalus只作为证据，不输出已验证的属级归类。输出记录规则文件SHA-256。

## 目录

```text
src/fishbarcode/       数据审计、分组划分、BLAST基线和命令行
scripts/              下载、工具解压、报告生成
tests/                数据正确性、分组防重叠和结果解析测试
reports/              小型、可审阅的实际运行摘要与来源记录
docs/                 数据可行性报告
data/raw/             原始快照（忽略版本控制）
data/processed/       清洗记录、排除原因与冲突（忽略版本控制）
data/splits/          参考、开发、保留测试与成员清单（忽略版本控制）
data/examples/        带来源和许可的真实开发样例
data/blastdb/         生成的数据库（忽略版本控制）
artifacts/            完整命中、预测和运行日志（忽略版本控制）
tools/                项目内BLAST工具包（忽略版本控制）
```

## 解释边界

相似度、覆盖度与bit score均不是分类正确概率。单标记可能无法区分部分物种；来源标签不等于重新鉴定结论。
近似但非完全相同的同种序列可跨已知物种集合，本项目不宣称跨同源性泛化。数据冲突被隔离会降低当前任务歧义，报告中明确披露。
目前已有实验性的物种分配/保留判断规则、跨来源便利队列验证和本地 Web 原型，并对跨物种最高分并列强制复核；仍未完成可靠未知识别、属级回退或正确率概率校准。前文各研究阶段的“未开发产品”描述指当时状态，当前功能以工作台使用说明和验收记录为准。
