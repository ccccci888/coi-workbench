"""Persist an evidence-based method choice and a concrete product contribution plan."""
from pathlib import Path
import json
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import mature_methods as study
from fishbarcode.baseline import digest
from fishbarcode.data import save_json, write_tsv

root = study.ROOT
read = study.read
summary = read(root / "summary.json")
audit = read(root / "audit.json")
model = read(root / "reference_model.json")
metadata = read(root / "metadata.json")
integration_path = root / "selected_cli/integration_check.json"
integration = read(integration_path) if integration_path.exists() else None
assert not audit["failed"]
labels = {"blast_rule": "BLAST规则", "rf_base": "旧随机森林", "sintax_default": "SINTAX默认0.80", "sintax_calibrated": "SINTAX校准0.95",
          "epa_default": "EPA-ng＋Gappa默认", "epa_calibrated": "EPA-ng＋Gappa校准0.92"}
order = ["blast_rule", "rf_base", "sintax_default", "sintax_calibrated", "epa_default", "epa_calibrated"]
tables = {}
for panel, denominator in [("development", 300), ("external", 55)]:
    unknown_n = 600 if panel == "development" else 18
    tables[panel] = "\n".join(f"| {labels[name]} | {summary['metrics'][panel][name]['known_correct_assignments']}/{denominator} | "
                               f"{summary['metrics'][panel][name]['known_wrong_assignments']} | {summary['metrics'][panel][name]['unknown_false_assignments']}/{unknown_n} | "
                               f"{summary['metrics'][panel][name]['balanced_utility']:.4f} |" for name in order)
write_tsv(root / "comparison_table.tsv", [{"panel": panel, "method": name, **{key: value for key, value in score.items() if not isinstance(value, dict)}}
                                         for panel, values in summary["metrics"].items() for name, score in values.items()])

reference = study.coverage.ROOT / "ref4/reference"
policy = {"version": 1, "default_method": "tie_guard", "reference_sha256": digest(reference / "sequences.fasta"),
          "reference_metadata_sha256": digest(reference / "metadata.tsv"), "evaluated_query_length_bp": [min(int(row["query_length"]) for row in metadata), max(int(row["query_length"]) for row in metadata)],
          "policies": {"tie_guard": {"kind": "tie_guard", "thresholds": {"identity_percent": 95.0, "coverage_fraction": .8, "species_margin_fraction": 0.0}}},
          "scope": "Selected prototype rule for this exact 264-reference snapshot; observed query lengths/scenarios only, not a universal species boundary or external reliability guarantee.",
          "selection_report": "docs/mature_method_selection.md", "mature_comparison_sha256": digest(root / "summary.json")}
save_json(Path("reports/selected_method_policy.json"), policy)
selection = {"schema": "fishbarcode.method-selection.v1", "status": "prototype_method_selected", "scientific_algorithmic_novelty_established": False,
             "primary": {"engine": "NCBI BLAST+", "version": "2.17.0+", "policy": "reports/selected_method_policy.json", "policy_sha256": digest(Path("reports/selected_method_policy.json")),
                         "reference_directory": str(reference), "reference_records": 264, "reference_species": 66, "calibrated_correctness_probability": False},
             "optional_review": {"engine": "MAFFT + IQ-TREE + EPA-ng + Gappa", "enabled_by_default": False, "image_id": model["image"]["id"],
                                 "purpose": "Reference-tree placement and engine disagreement evidence; no automatic override of primary labels."},
             "rejected_as_core_novelty": ["Unstable handcrafted verifier features", "Unverified claim that a local model is globally best", "Styling-only web wrapper"],
             "product_contributions": ["Per-sequence evidence/provenance chain", "Conflict/ambiguity review queue with recorded reasons", "Versioned reference libraries and reproducible run exports"],
             "scope": "Method and backend workflow selection, not a deployed web product. Full 8059-record library requires a new snapshot and validation before replacing this reference."}
save_json(Path("configs/selected_method.json"), selection)

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "svg.fonttype": "none"})
fig, axes = plt.subplots(2, 2, figsize=(14, 8), layout="constrained")
names = ["BLAST rule", "Old RF", "SINTAX .80", "SINTAX .95", "EPA default", "EPA .92"]
colors = ["#475569", "#94a3b8", "#60a5fa", "#2563eb", "#c4b5fd", "#7c3aed"]
for col, panel in enumerate(["development", "external"]):
    for row, metric, text in [(0, "known_correct_assignment_rate_macro_species", "Known correct: higher is better"),
                              (1, "unknown_false_assignment_rate_macro_species", "Unknown false assignment: lower is better")]:
        ax = axes[row, col]
        values = [100 * summary["metrics"][panel][name][metric] for name in order]
        bars = ax.bar(names, values, color=colors)
        ax.bar_label(bars, labels=[f"{v:.1f}" for v in values], padding=3, fontsize=8)
        ax.set_ylim(0, 108 if row == 0 else 80)
        ax.tick_params(axis="x", rotation=25)
        ax.set_ylabel("Species macro-average (%)")
        ax.set_title(("900-query development replay" if panel == "development" else "73-native-sequence external replay") + "\n" + text, fontsize=10)
        ax.yaxis.grid(alpha=.2)
        ax.set_axisbelow(True)
fig.suptitle("Established method selection on previously inspected datasets\nReference-only fitting; thresholds from calibration; not new independent confirmation", fontsize=13)
for extension in ["png", "svg"]:
    fig.savefig(root / f"comparison.{extension}", dpi=180)
plt.close(fig)

report = f"""# 成熟方法选型与产品创新路线

## 这次的决定

自研局部特征尚未形成稳定分类收益，不再将其作为核心算法创新。
本轮实际接入并运行VSEARCH-SINTAX和MAFFT＋IQ-TREE＋EPA-ng＋Gappa，与原BLAST规则及随机森林在相同数据上比较。
当前任务需要兼顾已知识别与未知拒绝，按已测试条件选择**BLAST+配合固定阈值与跨物种并列保护为原型主引擎**，
系统发育放置保留为可选复核证据；不默认用它覆盖主结果。选择配置和兼容现有CLI的策略包已经保存。
这是适合本项目现有证据的成熟方案选择，不能称为全市场或所有鱼类任务的最优算法。

## 文献和新方向核查

2026年的[系统比较](https://doi.org/10.1111/2041-210x.70358)在节肢动物COI任务中发现系统发育放置表现突出；其数据不是鱼类，不能直接代入本项目。
据此重点试验EPA-ng及轻量的SINTAX，参数参考作者[固定版本代码](https://github.com/jorsholm/taxclass/tree/897d7c08c34ad35aaec3db8cb176564ce13e0145)。

| 方向 | 本轮处理 | 判断边界 |
|---|---|---|
| [EPA-ng](https://github.com/pierrebarbera/epa-ng)＋[Gappa](https://github.com/lczech/gappa) | 已真实运行参考树分类 | 已有成熟方法；本地采用鱼类粗分类＋属＋种的缩减层级，不是原文7层级精确复现 |
| [VSEARCH-SINTAX](https://github.com/torognes/vsearch) | 已真实运行k-mer自举分类 | 已有成熟方法；报告默认与校准阈值 |
| [PROTAX](https://doi.org/10.1093/bioinformatics/btw346) | 已查阅论文与官方代码，未在本轮训练 | 可显式表示未知分支；没有本任务实测结果，不能纳入本地排名 |
| [BarcodeBERT](https://cs.uwaterloo.ca/~lila/pdfs/BarcodeBERT_Bioinformatics.pdf) | 查阅研究，未做鱼类迁移训练 | 公开研究主要基于无脊椎条形码；不能把其原结果当成鱼类效果 |
| [地理/生态位信息融合](https://doi.org/10.1111/2041-210X.14440) | 查阅研究，当前不作为核心 | 这是已有思路；需要建立可靠的分布/采样信息与专门验证，当前未实现 |

本轮没有“找到新的科学算法”。软件工程课程项目可以采用成熟算法，将自己的贡献放在可验证的系统能力上；失败试验可以作为分析材料，不能包装成成功创新。

## 相同条件下的真实对照

- 参考库固定为264条、66个物种，和上一轮4参考库完全相同。
- 校准960条，仅用于选择成熟方法的阈值；树和SINTAX数据库只使用参考序列。
- 开发回放900条，包含300已知、600未知查询；外部回放73条，包含55已知、18未知。
- 两批回放已在前几轮查看，因此是方法选型证据，**不是新增独立验证**。原最终测试集仍未使用。
- 没有为新方法补充参考记录、调整物种真值或删除不利查询。

### 开发回放

| 方法 | 已知正确 | 已知错分 | 未知误接收 | 平衡效用 |
|---|---:|---:|---:|---:|
{tables['development']}

### 外部天然序列回放

| 方法 | 已知正确 | 已知错分 | 未知误接收 | 平衡效用 |
|---|---:|---:|---:|---:|
{tables['external']}

平衡效用＝0.5×物种宏平均已知正确率＋0.5×物种宏平均未知拒绝率。外部每种记录数不同，所以宏平均不等于按条数比例。
EPA校准版和BLAST在外部回放均有46条已知正确、2条未知误接收，但正确物种分布不同，宏平均效用也不同。
不能只看相同总数就断言所有具体样本或方法效果相同。

![成熟方法同条件对照](comparison.png)

EPA和SINTAX在开发回放中保留更多正确已知，但未知误接收也更多。对本项目的开放参考库问题，这个取舍不优于成熟BLAST规则。
旧RF在内部回放较好，在外部回放没有优势，继续不作为产品默认或新算法贡献。
这些数据无法排除更大的参考库、完整层级或其他设置改变结论；没有测试过的方法也不能被宣布更差。

## 工具、拟合与数值核查

实际工具：MAFFT 7.505、IQ-TREE 2.4.0、EPA-ng 0.3.8、Gappa 0.8.5、VSEARCH 2.30.0。
前端宿主仍为Windows；工具在独立Docker镜像内运行，运行时禁网，只挂载本轮实验目录。工具来源和二进制SHA-256保存在tools/mature/。
镜像ID：`{model['image']['id']}`。

参考先做方向检查和多序列比对，按公开NCBI谱系确定软骨鱼外群，再构建粗分类、属、种的约束树。
NCBI查询同物异名仅用于核对粗分类，不重写项目物种标签。IQ-TREE使用GTR+G4、固定种子和-fast；估计的替换参数显式传给EPA。
每批查询作为片段加入固定比对坐标，参考比对逐碱基保持不变，查询不能参与参考树估计。
Gappa的每查询文本权重按约4位有效数字输出，解析校验使用对应舍入误差预算；负的微小残差截为0，不把打印舍入当成概率异常。
所有置信度都是相应方法的支持量，不等于已经验证的分类正确概率。

默认SINTAX支持阈值0.8；EPA默认按已观察子分支与未分配父分支质量下降层级，出现未知占优或并列则复核。
在同一校准集上要求已知正确率至少95%，阈值网格0～1步长0.01，最大化平衡效用。
得到SINTAX阈值0.95、EPA阈值0.92；回放未参与此选择。没有反复调到回放最好。
成对属簇bootstrap结果完整保存于summary.json，但因数据已查看，全部比较仍按描述性回放解释。

参考构建约{sum(model['runs'][key]['seconds'] for key in ['reference_alignment','constraint','tree','sintax_db']):.1f}秒。
900条开发查询的参考坐标比对约94.7秒，EPA放置约1.1秒，Gappa映射约0.5秒，SINTAX约0.7秒。
这些是本机本次测量，不是跨硬件性能承诺。启用树复核时主要成本在查询比对，应采用后台批处理。

## 产品上可以做的三项实质贡献

### 1. 每条序列都能追溯的证据链

用户上传FASTA后，查看候选物种、比对覆盖、一致位置/差异位置、相近候选、原参考登录号和库版本。
每次运行保存查询SHA-256、参考快照SHA-256、算法/阈值版本和结果摘要，可按同一配置复现并导出科研报告。
这项价值用来源字段完整性、导出完整性和复现一致性验证，不声称提高物种分类准确率。

### 2. 帮助处理冲突的复核队列

将跨物种最高分并列、证据不足、不同引擎结果不一致，以及用户提供的暂定鉴定名与序列证据不一致的记录进入复核队列。
点击即可并排看候选比对和可选树放置；人工备注形成追加式记录，不覆盖原始序列或原鉴定标签。
未知物种不能仅凭队列标记被确定；复核排序是工作流优先级，不伪装成未知概率。
效果通过预设冲突案例的提示正确性、复核任务步骤/耗时等工程或使用评估验证，尚未完成的人类使用评估不编造数据。

### 3. 参考库质量与覆盖报告

导入参考库时显示完全重复、跨物种相同序列、未解析标签、每种参考数量及版本变更。
对候选显示当前查询覆盖区域内参考是否具备区分信息，并标注这只是已观察参考范围的证据。
未来如增加“建议补测哪段”的功能，应单独验证区分位点建议，不承诺补测必然确定真实物种。
目前8059条清洗数据可作为后续扩库候选，不能直接用66种库的验证结论为全库性能背书。

这些是待实现、待验证的产品/工程贡献，不能写成当前已经完成的功能；本轮仅完成算法选择、可运行工具链与策略包。

## 推荐论文主线

建议题目：**《面向鱼类DNA条形码鉴定的可追溯证据分析与复核系统设计与实现》**。
论文以成熟生物计算方法、数据来源与质量控制、系统设计、证据表达和实际功能评估为主。
原先失败或不稳定的算法探索保留为选型依据或附录，不作为核心创新成果。
正式8000字正文仍须按工作区《论文撰写规范.doc》排版；当前不是论文终稿，也没有开发Web界面。

## 可直接复用的配置

- `configs/selected_method.json`：原型主引擎与可选复核引擎的选型记录。
- `reports/selected_method_policy.json`：兼容现有apply-policy命令的策略包，绑定264条参考及其元数据SHA-256。
- `artifacts/mature_methods/`：固定输入、比对、树、SINTAX数据库、EPA放置、逐条结果、阈值表、执行日志和审计。
- `experiments/mature_methods_protocol.json`：训练/回放前固定方案；作者代码版本、工具来源均留档。

策略95%一致率/80%覆盖度只表示当前快照下的选定操作点，不是普遍生物物种边界，也不保证未知检测可靠。
后续产品采用同一快照先跑通完整流程；更换参考库、标记或输出范围后须重新核验。

选定主引擎的CLI集成核查：{('已经完成，对73条既有外部查询重新检索并加载新策略，逐条分配决定与选型回放一致，策略哈希核验通过；见selected_cli/integration_check.json。' if integration else '尚待执行端到端CLI集成核查。')}

既有33项单元测试通过，本轮{audit['passed']}项审计通过，包括序列方向/内容、约束树拓扑、参考坐标冻结、全部1933条查询完整返回、阈值重算和旧输出哈希。
原最终测试仍保留到方法与产品流程固定后。未来新增独立确认应与本轮方法选型回放分开报告。
"""
(root / "selection_report.md").write_text(report, encoding="utf-8")
figure_dir = Path("docs/figures")
figure_dir.mkdir(exist_ok=True)
for extension in ["png", "svg"]:
    shutil.copyfile(root / f"comparison.{extension}", figure_dir / f"mature_methods_comparison.{extension}")
Path("docs/mature_method_selection.md").write_text(report.replace("](comparison.png)", "](figures/mature_methods_comparison.png)"), encoding="utf-8")
save_json(Path("reports/mature_methods_summary.json"), {**summary, "audit": audit, "selection": selection, "tool_image": model["image"], "selected_cli_integration": integration})
print(json.dumps({"report": "docs/mature_method_selection.md", "primary": selection["primary"]["engine"], "secondary": selection["optional_review"]["engine"],
                  "policy_file": "reports/selected_method_policy.json", "scientific_algorithmic_novelty_established": False}, indent=2))
