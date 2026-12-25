"""Publish the complete frozen comparison and descriptive error analysis; no fitting."""
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from fishbarcode.baseline import digest
from fishbarcode.data import save_json, write_tsv


root = Path("artifacts/fresh_development")
read = lambda path: json.loads(Path(path).read_text(encoding="utf-8"))
summary = read(root / "summary.json")
training = read(root / "training_manifest.json")
panel = read(root / "panel_manifest.json")
audit = read(root / "audit.json")
validation = read(root / "validation.json")
assert not audit["failed"]
with (root / "validation_decisions.tsv").open(encoding="utf-8", newline="") as handle:
    decisions = list(csv.DictReader(handle, delimiter="\t"))
by_method = defaultdict(dict)
for row in decisions:
    row["assigned_species"] = row["assigned_species"] or None
    by_method[row["method"]][row["query_id"]] = row
source = {row["query_id"]: row for row in validation}
order = ["rule_transferred", "rule_tuned", "lr_base", "lr_local", "lr_local_hard", "rf_base_hard", "rf_local_hard"]
labels = {"rule_transferred": "原阈值规则（95%/80%）", "rule_tuned": "新校准集调优规则", "lr_base": "逻辑回归：普通特征",
          "lr_local": "逻辑回归：加入局部特征", "lr_local_hard": "逻辑回归：局部特征＋难例",
          "rf_base_hard": "随机森林：普通特征＋难例", "rf_local_hard": "随机森林：局部特征＋难例"}
table = []
for name in order:
    score = summary["validation"][name]
    table.append(f"| {labels[name]} | {score['known_correct_assignments']}/600 | {score['known_correct_assignment_rate_macro_species']:.2%} | "
                 f"{score['unknown_false_assignments']}/600 | {score['unknown_false_assignment_rate_macro_species']:.2%} | {score['balanced_utility']:.4f} |")
write_tsv(root / "comparison_table.tsv", [{"method": name, **{key: value for key, value in summary["validation"][name].items() if not isinstance(value, dict)}} for name in order])

errors = []
for name in order:
    for identifier, decided in by_method[name].items():
        if decided["known_status"] != "unknown" or not decided["assigned_species"]:
            continue
        row = source[identifier]
        errors.append({"method": name, "query_id": identifier, "parent_id": row["parent_id"], "true_species": row["species"],
                       "assigned_species": decided["assigned_species"], "same_genus": decided["assigned_species"].split()[0] == row["genus"],
                       "scenario": row["scenario"], "top_identity": row["features"]["top_identity"],
                       "top_coverage": row["features"]["top_coverage"], "species_margin": row["features"]["species_margin"],
                       "reference_pair_divergence": row["features"]["reference_pair_divergence"]})
write_tsv(root / "unknown_errors.tsv", errors)
analysis = {}
for name in order:
    selected = [row for row in errors if row["method"] == name]
    analysis[name] = {"unknown_errors": len(selected), "affected_unknown_species": len({row["true_species"] for row in selected}),
                      "same_genus_errors": sum(row["same_genus"] for row in selected),
                      "errors_with_top_identity_at_least_99_percent": sum(row["top_identity"] >= 0.99 for row in selected),
                      "errors_by_species": dict(sorted(Counter(row["true_species"] for row in selected).items())),
                      "errors_by_scenario": dict(sorted(Counter(row["scenario"] for row in selected).items()))}
for key, comparator in [("local_vs_base_rf", "rf_base_hard"), ("local_rf_vs_rule", "rule_tuned")]:
    counts = Counter()
    for identifier, a in by_method["rf_local_hard"].items():
        b = by_method[comparator][identifier]
        if a["known_status"] == "known":
            x = a["assigned_species"] == a["species"]
            y = b["assigned_species"] == b["species"]
            counts["known_correct_gained"] += int(x and not y)
            counts["known_correct_lost"] += int(y and not x)
        else:
            x, y = a["assigned_species"] is None, b["assigned_species"] is None
            counts["unknown_errors_prevented"] += int(x and not y)
            counts["unknown_errors_added"] += int(y and not x)
    analysis[key] = dict(counts)
save_json(root / "error_analysis.json", analysis)

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.spines.top": False,
                     "axes.spines.right": False, "svg.fonttype": "none"})
plot_order = order[1:]
plot_labels = ["Tuned rule", "LR base", "LR + local", "LR local + hard", "RF base + hard", "RF local + hard"]
colors = ["#64748b", "#60a5fa", "#3b82f6", "#2563eb", "#34d399", "#059669"]
fig, axes = plt.subplots(1, 2, figsize=(13, 5), layout="constrained")
for ax, metric, title in [(axes[0], "known_correct_assignment_rate_macro_species", "Known correct assignment: higher is better"),
                           (axes[1], "unknown_false_assignment_rate_macro_species", "Unknown false assignment: lower is better")]:
    values = [100 * summary["validation"][name][metric] for name in plot_order]
    bars = ax.bar(plot_labels, values, color=colors)
    ax.bar_label(bars, labels=[f"{value:.2f}%" for value in values], padding=4)
    ax.set_ylim(0, 105 if ax is axes[0] else 15)
    ax.set_ylabel("Macro-average across species (%)")
    ax.set_title(title, fontsize=11)
    ax.tick_params(axis="x", rotation=25)
    ax.yaxis.grid(alpha=0.2)
    ax.set_axisbelow(True)
fig.suptitle("Fresh development validation: 60 known + 30 unknown species\n45 held-out query genera; 120 parents / 1,200 derived queries", fontsize=13)
for extension in ["png", "svg"]:
    fig.savefig(root / f"comparison.{extension}", dpi=180)
plt.close(fig)

primary = summary["comparisons"]["primary_local_feature_increment"]
secondary = summary["comparisons"]["secondary_vs_tuned_rule"]
pair = analysis["local_vs_base_rf"]
full_errors = analysis["rf_local_hard"]
error_table = "\n".join(f"| {species} | {count} |" for species, count in full_errors["errors_by_species"].items())
strata_table = "\n".join(f"| {labels[name]} | {summary['validation'][name]['unknown_false_assignment_by_stratum_macro_species']['congeneric_unknown']:.2%} | "
                          f"{summary['validation'][name]['unknown_false_assignment_by_stratum_macro_species']['novel_genus_unknown']:.2%} |" for name in order[1:])
threshold_table = "\n".join(f"| {labels[name]} | {item['threshold']:.2f} | {item['oof_operating_point']['known_correct']:.2%} | "
                             f"{item['oof_operating_point']['unknown_false']:.2%} |" for name, item in training["models"].items())
report = f"""# 新物种开发验证：局部特征是否有可重复收益

## 结论

本轮完成5个最终监督模型、15次按属分组的交叉验证拟合，以及从未用于前几轮实验的新物种验证。局部特征在随机森林中的增量未复现：
普通特征＋难例为561/600个已知查询正确，局部特征＋难例为560/600；两者均误接收53/600个未知查询。
主要比较的平衡效用差为{100*primary['balanced_utility_difference']:.3f}个百分点，配对属簇bootstrap 95%区间为
[{100*primary['percentile_interval_95'][0]:.3f}, {100*primary['percentile_interval_95'][1]:.3f}]个百分点。
现有证据不足以将“局部特征＋难例”写成已验证的创新成果。

## 预先固定的数据与流程

- 协议种子2026120703，在新面板检索和结果产生前固定；协议SHA-256：`{training['protocol_sha256']}`。
- 从既有清洗集合中排除旧100个物种涉及的全部81个属，包含保留测试标签对应的属；仅使用旧划分清单，不读取旧最终查询。
- 按确定性哈希选择90个新属、180个物种：30个属各含2个已知＋1个未知，30个属各含2个已知，30个属各含1个未知。
- 已知物种各取2个独立标本/完全序列连通组作参考，另1组作查询；未知物种取2组作查询，不进入参考库。固定参考共240条、120个物种。
- 每类属各半进入校准和新验证。每侧45个属、60个已知和30个未知物种，共120个查询来源组。校准与验证的查询属、物种、标本、完整序列组和衍生片段完全序列组无重叠。
- 每个来源生成10种条件：全长无扰动，加100/200/400 bp各0%/1%/3%替换；每长度1个窗口。每侧1200条查询，**并非1200个独立标本**。
- 校准另增600条“移除本物种全部参考候选”的模拟难例；模拟不增加真实标本，不进入共同阈值选择集。保留原数据库E-value过滤，不能等同重新建库。
- BLAST使用全部240条参考，先按物种选最佳命中；同分跨物种和无命中均要求复核。所有模型共用此保护规则。
- 在校准集内做3折按属交叉验证，同属原始和模拟样本始终同折。特征不接收真实查询标签；标准化仅拟合训练折。
- 五个模型及阈值全部落盘后才评分新验证。训练程序只加载校准特征文件，新验证特征文件没有监督目标列。验证后未改模型或阈值。
- 共享带物种标签的固定参考库包含两侧已知物种，因此是**查询属分离的验真模型验证**，不是整个检索系统对完全不可见参考分类单元的测试。

## 训练、校准与公平对照

模型是对BLAST最高候选进行“接受或复核”的二分类验真器，不是端到端DNA神经网络。基础6项特征与局部6项特征、权重预算及森林参数沿用上一轮设计。
逻辑回归C=1，max_iter=2000；随机森林200棵树、最大深度6、最小叶子5。已实际保存3个逻辑回归和2个随机森林模型。

本轮预先声明两项调整：逻辑回归标准化不加权，仅分类器加权，避免上一轮恒定列的加权方差舍入警告；
已知正确率约束改为可唯一正确检索上限的95%，以容纳近缘物种固有的不可区分情况。这不是上一轮数值设置的完全复制。
校准可唯一正确检索上限为{training['known_retrieval_ceiling_calibration']:.2%}，故共同操作约束为{training['known_correct_floor']:.3%}。
各模型只在相同1200条原始校准查询的属外OOF分数上选择阈值，以平衡效用最大为目标。

| 模型 | 接受分数阈值 | OOF已知正确率 | OOF未知误接收率 |
|---|---:|---:|---:|
{threshold_table}

另设原95%一致率/80%覆盖度规则和新校准集网格调优规则，均保留跨物种同分保护。
新网格最终仍选中一致率{training['rules']['rule_tuned']['identity']:g}%、覆盖度{100*training['rules']['rule_tuned']['coverage']:g}%，两条规则在本次验证输出相同。
分数不是校准概率；校准约束不构成验证集表现保证。

## 新开发验证结果

已知600条来自60物种，未知600条来自30物种，每个物种在各自状态内查询数相同，所以微平均与物种宏平均在本轮一致。
平衡效用＝0.5×已知正确率＋0.5×未知拒绝率。拒绝已知和错认已知均不计正确，避免靠全部拒绝得到虚高分。

| 方法 | 已知正确 | 已知正确率 | 未知误接收 | 未知误接收率 | 平衡效用 |
|---|---:|---:|---:|---:|---:|
{chr(10).join(table)}

![新开发验证对比](comparison.png)

验证已知的唯一正确检索上限为{summary['known_retrieval_ceiling_validation']:.2%}，这是该候选检索配置下的上限，不是生物学分类极限。
所有方法在本面板内已接受的已知查询均未错分，但未知样本仍有误接收，不能据此宣称系统“100%准确”。

## 预先声明的比较与不确定性

主要比较是局部随机森林与普通随机森林，两者都使用难例；未知错误数相同，具体查询也{('完全相同' if pair['unknown_errors_prevented'] == pair['unknown_errors_added'] == 0 else '存在置换')}。
局部模型新增正确已知{pair['known_correct_gained']}条，失去{pair['known_correct_lost']}条。
平衡效用差{100*primary['balanced_utility_difference']:.3f}个百分点，95%区间[{100*primary['percentile_interval_95'][0]:.3f}, {100*primary['percentile_interval_95'][1]:.3f}]。

次要比较为局部随机森林与新调优规则：平衡效用差{100*secondary['balanced_utility_difference']:.3f}个百分点，95%区间
[{100*secondary['percentile_interval_95'][0]:.3f}, {100*secondary['percentile_interval_95'][1]:.3f}]，区间跨0。
区间使用1000次配对属簇bootstrap，分别在三类属中重采样，每次将同属全部物种、来源和片段共同保留，同属的已知与未知表现保持关联。
这反映当前集合内的抽样不确定性，不能覆盖标签错误、数据来源偏差或所有模型选择的不确定性，也不能视为外部泛化证明。

逻辑回归加入局部特征后，未知误接收由46降到43、已知正确由561降到560，是较小的取舍；这不是预先声明的主要成功判据。
加入模拟难例的逻辑回归未知误接收反而升到56。当前实验不支持新增特征或模拟难例普遍有效，不能只挑最好的一行作为结论。

## 错误集中在哪里

新验证未知包含15个同属近缘未知物种及15个新属未知物种，各300条。

| 方法 | 同属近缘未知误接收率 | 新属未知误接收率 |
|---|---:|---:|
{strata_table}

局部随机森林的{full_errors['unknown_errors']}个未知误接收涉及{full_errors['affected_unknown_species']}个物种，其中{full_errors['same_genus_errors']}个误接收的预测物种与真实物种同属；
{full_errors['errors_with_top_identity_at_least_99_percent']}条错误的一致率至少99%。高一致率仍不等于物种身份可靠。

| 被误接收的未知物种 | 错误查询数 |
|---|---:|
{error_table}

逐条查询、场景、预测标签、覆盖度、一致率、候选间距和局部参考分歧见 `unknown_errors.tsv`。
这些是本轮验证后的描述性分析；若据此设计下一种方法，应预先冻结方案并使用新的验证数据，不能继续在这1200条上调到更好后仍称独立验证。

## 当前决定与下一步研究

保留本轮负结果，不把“局部特征＋难例”作为论文已成功的创新点，也不将实验模型接入产品。
更值得继续检查的问题是：短片段到底覆盖了多少能够区分近缘种的参考信息，以及未知物种的高相似命中为何仍被接收。
可先研究参考序列的区分位点覆盖与种内/种间距离重叠，判断能否定义可检验的“证据不足”规则；这是待验证假设，新增数据和独立检验仍然必要。
参考物种每种仅2个独立组，不能认为已经覆盖种内多样性；增加参考覆盖和独立来源验证也是实际限制。

## 检查、文件与复现

既有33项单元测试通过；本轮{audit['passed']}项审计通过，包括查询重建、替换数、属与标本隔离、已拟合参数、模型重载复现、非负有限方差、bootstrap复现和旧实验哈希。
旧最终测试集仍保留，未计算预测指标；未开发Web/API等产品界面。

数据来源仍为CSIRO澳大利亚海鱼COI公开参考集v3（CC BY 4.0），已做清洗、子集选择与模拟修改。
来源：Appleyard et al., DOI [10.25919/8haz-aa91](https://doi.org/10.25919/8haz-aa91)。本轮只用了同一集合；不是跨地区、跨机构或独立采样验证。
清洗上游隔离了跨物种完全相同序列，可能降低真实任务歧义；原标签也不等于重新进行物种鉴定。

实验目录：`artifacts/fresh_development/`。主要文件：

- `panel_manifest.json`、`membership.tsv`、`queries.tsv`：样本、固定划分与哈希。
- `search/run.json`、`search/hits.tsv`：检索参数、版本和完整命中。
- `calibration.json`、`validation.json`、`feature_manifest.json`：特征与输入绑定。
- `training_manifest.json`、`models/*.joblib`、`*_oof.tsv`、`*_threshold_grid.tsv`：实际模型、校准过程和冻结记录。
- `summary.json`、`validation_decisions.tsv`、`per_species.tsv`、`per_scenario.json`：完整结果。
- `error_analysis.json`、`unknown_errors.tsv`、`audit.json`、`comparison.png/svg`：误判、审计与图。
- `runner_snapshot.py`：本轮训练和评价执行代码快照，SHA-256 `{training['runner_sha256']}`。

从干净的实验输出目录依次执行（已存在的完成结果会阻止覆盖）：

```powershell
.\\.venv\\Scripts\\python.exe experiments/fresh_development.py prepare
.\\.venv\\Scripts\\python.exe experiments/fresh_development.py search
.\\.venv\\Scripts\\python.exe experiments/fresh_development.py train
.\\.venv\\Scripts\\python.exe experiments/fresh_development.py evaluate
.\\.venv\\Scripts\\python.exe experiments/validate_fresh_development.py
.\\.venv\\Scripts\\python.exe experiments/summarize_fresh_development.py
```

BLAST需普通本机临时路径；本环境沙箱特殊临时路径会引发NCBI库错误。依赖版本见 `training_manifest.json`；实验环境用根目录 `requirements-experiments.lock.txt` 安装。
保存的joblib只用于本机生成的可信实验文件。
"""
(root / "results.md").write_text(report, encoding="utf-8")
docs = Path("docs/fresh_development_report.md")
figure_directory = Path("docs/figures")
figure_directory.mkdir(exist_ok=True)
for extension in ["png", "svg"]:
    shutil.copyfile(root / f"comparison.{extension}", figure_directory / f"fresh_development_comparison.{extension}")
docs.write_text(report.replace("](comparison.png)", "](figures/fresh_development_comparison.png)"), encoding="utf-8")
save_json(Path("reports/fresh_development_summary.json"), {**summary, "training": training, "audit": audit,
                                                        "error_analysis": analysis, "protocol": panel["protocol"]})
print(json.dumps({"report": str(docs), "unknown_error_species": full_errors["errors_by_species"], "pair_changes": analysis["local_vs_base_rf"],
                  "same_genus_errors": full_errors["same_genus_errors"], "high_identity_errors": full_errors["errors_with_top_identity_at_least_99_percent"]}, indent=2))
