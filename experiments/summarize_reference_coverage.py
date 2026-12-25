"""Publish paired reference-coverage outcomes and descriptive feature shifts only."""
from collections import Counter, defaultdict
from pathlib import Path
import json
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import reference_coverage as study
import reference_evidence as evidence
from fishbarcode.data import save_json, write_tsv


root = study.ROOT
read = study.read
summary = read(root / "summary.json")
training = read(root / "training_manifest.json")
panel = read(root / "panel_manifest.json")
audit = read(root / "audit.json")
assert not audit["failed"]
cases = {size: {fold: {row["query_id"]: row for row in read(root / f"ref{size}/{fold}.json")} for fold in ["calibration", "validation"]} for size in [2, 4]}
decisions = evidence.tsv(root / "validation_decisions.tsv")
by_method = defaultdict(dict)
for row in decisions:
    row["assigned_species"] = row["assigned_species"] or None
    by_method[row["method"]][row["query_id"]] = row
families = ["rule_tuned", "lr_base", "lr_evidence", "rf_base", "rf_evidence"]
labels = {"rule_tuned": "调优固定规则", "lr_base": "逻辑回归：基础特征", "lr_evidence": "逻辑回归：参考证据", "rf_base": "随机森林：基础特征", "rf_evidence": "随机森林：参考证据"}
table = []
for family in families:
    for size in [2, 4]:
        score = summary["validation"][f"ref{size}_{family}"]
        table.append(f"| {labels[family]} | {size} | {score['known_correct_assignments']}/300 | {score['known_correct_assignment_rate_macro_species']:.2%} | "
                     f"{score['unknown_false_assignments']}/600 | {score['unknown_false_assignment_rate_macro_species']:.2%} | {score['balanced_utility']:.4f} |")
write_tsv(root / "comparison_table.tsv", [{"method": name, **{key: value for key, value in score.items() if not isinstance(value, dict)}} for name, score in summary["validation"].items()])
paired, changed_rows = {}, []
for family in families:
    counts, species_changes = Counter(), defaultdict(Counter)
    for identifier, a in by_method[f"ref2_{family}"].items():
        b = by_method[f"ref4_{family}"][identifier]
        if a["known_status"] == "known":
            x, y = a["assigned_species"] == a["species"], b["assigned_species"] == b["species"]
            counts["known_correct_gained"] += int(y and not x)
            counts["known_correct_lost"] += int(x and not y)
        else:
            x, y = a["assigned_species"] is not None, b["assigned_species"] is not None
            prevented, added = int(x and not y), int(y and not x)
            counts["unknown_errors_prevented"] += prevented
            counts["unknown_errors_added"] += added
            species_changes[a["species"]]["prevented"] += prevented
            species_changes[a["species"]]["added"] += added
        if a["assigned_species"] != b["assigned_species"]:
            changed_rows.append({"model_family": family, "query_id": identifier, "species": a["species"], "known_status": a["known_status"],
                                 "scenario": a["scenario"], "ref2_assigned": a["assigned_species"], "ref4_assigned": b["assigned_species"]})
    paired[family] = {"counts": dict(counts), "unknown_species_changes": {s: dict(v) for s, v in species_changes.items() if any(v.values())}}
write_tsv(root / "paired_changed_decisions.tsv", changed_rows)
shifts = {}
for fold in ["calibration", "validation"]:
    shifts[fold] = {}
    for status in ["known", "unknown"]:
        pairs = [(a, cases[4][fold][identifier]) for identifier, a in cases[2][fold].items() if a["known_status"] == status]
        same_top = [(a, b) for a, b in pairs if a["top_species"] == b["top_species"]]
        full_top = [(a, b) for a, b in same_top if a["features"]["within_reference_overlap"] == b["features"]["within_reference_overlap"] == 1]
        same_pair = [(a, b) for a, b in pairs if [hit["species"] for hit in a["prediction"]["candidates"][:2]] == [hit["species"] for hit in b["prediction"]["candidates"][:2]]]
        full_pair = [(a, b) for a, b in same_pair if a["features"]["diagnostic_comparable_coverage"] == b["features"]["diagnostic_comparable_coverage"] == 1]
        shifts[fold][status] = {"queries": len(pairs), "top_species_changed": len(pairs) - len(same_top),
                               "same_top_and_complete_comparability": len(full_top),
                               "reference_variation_increased": sum(b["features"]["within_reference_variation"] > a["features"]["within_reference_variation"] + 1e-12 for a, b in full_top),
                               "query_outside_alleles_decreased": sum(b["features"]["query_outside_reference_alleles"] < a["features"]["query_outside_reference_alleles"] - 1e-12 for a, b in full_top),
                               "variation_monotonicity_violations": sum(b["features"]["within_reference_variation"] < a["features"]["within_reference_variation"] - 1e-12 for a, b in full_top),
                               "outside_alleles_monotonicity_violations": sum(b["features"]["query_outside_reference_alleles"] > a["features"]["query_outside_reference_alleles"] + 1e-12 for a, b in full_top),
                               "same_candidate_pair_and_complete_comparability": len(full_pair),
                               "observed_diagnostic_positions_decreased": sum(b["features"]["observed_diagnostic_site_count"] < a["features"]["observed_diagnostic_site_count"] for a, b in full_pair),
                               "diagnostic_monotonicity_violations": sum(b["features"]["observed_diagnostic_site_count"] > a["features"]["observed_diagnostic_site_count"] for a, b in full_pair),
                               "all_reference_overlap_at_least_80_percent": {str(size): sum(row["features"]["within_reference_overlap"] >= .8 for row in cases[size][fold].values() if row["known_status"] == status) for size in [2, 4]}}
diagnosis = {"paired_decision_changes": paired, "feature_shifts": shifts,
             "note": "Descriptive after validation. These are conditional feature shifts, not causal attribution of model errors. No thresholds were retuned."}
save_json(root / "diagnosis.json", diagnosis)
unknown_errors = []
for name, rows in by_method.items():
    size = int(name[3])
    for identifier, row in rows.items():
        if row["known_status"] == "unknown" and row["assigned_species"] is not None:
            unknown_errors.append({"method": name, "query_id": identifier, "species": row["species"], "assigned_species": row["assigned_species"],
                                   "same_genus": row["assigned_species"].split()[0] == row["genus"], "scenario": row["scenario"], **cases[size]["validation"][identifier]["features"]})
write_tsv(root / "unknown_errors.tsv", unknown_errors)

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "svg.fonttype": "none"})
fig, axes = plt.subplots(1, 2, figsize=(12.5, 5), layout="constrained")
x = np.arange(len(families))
for ax, metric, title in [(axes[0], "known_correct_assignment_rate_macro_species", "Known correct assignment: higher is better"),
                         (axes[1], "unknown_false_assignment_rate_macro_species", "Unknown false assignment: lower is better")]:
    for size, offset, color in [(2, -.19, "#60a5fa"), (4, .19, "#4338ca")]:
        values = [100 * summary["validation"][f"ref{size}_{family}"][metric] for family in families]
        bars = ax.bar(x + offset, values, width=.36, color=color, label=f"{size} references / species")
        ax.bar_label(bars, labels=[f"{v:.2f}" for v in values], padding=3, fontsize=8)
    ax.set_xticks(x, ["Tuned rule", "LR base", "LR evidence", "RF base", "RF evidence"], rotation=22)
    ax.set_ylim(0, 107 if ax is axes[0] else 24)
    ax.set_ylabel("Macro-average across species (%)")
    ax.set_title(title, fontsize=11)
    ax.yaxis.grid(alpha=.2)
    ax.set_axisbelow(True)
axes[0].legend(loc="lower right")
fig.suptitle("Nested reference coverage: same 900 queries / 90 source groups\n30 known + 30 unknown species, 40 new query genera", fontsize=13)
for extension in ["png", "svg"]:
    fig.savefig(root / f"comparison.{extension}", dpi=180)
plt.close(fig)
fig, ax = plt.subplots(figsize=(10, 3.8), layout="constrained")
keys = ["primary_reference_count_rf_base", "secondary_reference_count_lr_evidence", "ablation_feature_by_coverage_interaction"]
chart_labels = ["Primary: RF base, 4 - 2 refs", "Secondary: LR evidence, 4 - 2 refs", "Interaction: feature increment, 4 - 2 refs"]
for i, key in enumerate(keys):
    row = summary["comparisons"][key]
    point = 100 * row["balanced_utility_difference"]
    lower, upper = [100 * value for value in row["percentile_interval_95"]]
    ax.errorbar(point, i, xerr=[[point - lower], [upper - point]], fmt="o", color="#4338ca", capsize=5)
ax.set_yticks(range(3), chart_labels)
ax.invert_yaxis()
ax.axvline(0, color="#94a3b8", linestyle="--")
ax.set_xlabel("Macro-species balanced utility difference (percentage points)")
ax.set_title("Prespecified paired genus-cluster comparisons\n1,000 stratified draws, percentile 95% intervals; one collection", fontsize=11)
ax.xaxis.grid(alpha=.2)
for extension in ["png", "svg"]:
    fig.savefig(root / f"intervals.{extension}", dpi=180)
plt.close(fig)

primary, secondary, interaction = [summary["comparisons"][key] for key in keys]
threshold_table = "\n".join(f"| {name} | {row['threshold']:.2f} | {row['oof']['known_correct']:.2%} | {row['oof']['unknown_false']:.2%} |" for name, row in training["models"].items())
change_table = "\n".join(f"| {labels[family]} | {values['counts']['known_correct_gained']} | {values['counts']['known_correct_lost']} | "
                          f"{values['counts']['unknown_errors_prevented']} | {values['counts']['unknown_errors_added']} |" for family, values in paired.items())
shift = shifts["validation"]["unknown"]
report = f"""# 参考覆盖研究：每物种2组与4组独立参考的配对比较

## 结论

在同一批新查询上，增加参考对不同模型的影响不一致。预先指定的主要比较（基础随机森林，4组减2组）中，
已知正确均为289/300，未知误接收由83/600降至73/600。平衡效用提高{100*primary['balanced_utility_difference']:.3f}个百分点，
配对属簇bootstrap 95%区间为[{100*primary['percentile_interval_95'][0]:.3f}, {100*primary['percentile_interval_95'][1]:.3f}]个百分点。

参考证据逻辑回归则出现反方向结果：已知正确289/300升到290/300，未知误接收78/600升到107/600，
平衡效用差{100*secondary['balanced_utility_difference']:.3f}个百分点，95%区间[{100*secondary['percentile_interval_95'][0]:.3f}, {100*secondary['percentile_interval_95'][1]:.3f}]。
这支持本次固定抽样和训练流程下基础随机森林的小幅收益，同时暴露参考证据模型对参考规模的敏感性。
不能宣称“增加参考一定更好”或“证据特征已经稳定优于基础模型”。

## 本轮问题与控制方式

上一轮每种只有两个参考组，观察到的种内变化可能不足。本轮比较2组与4组，所有物种、已知/未知身份、查询片段、替换位置和查询长度完全相同，
2组参考嵌套于4组中；未知物种在两套库中均没有本物种参考。
因此结果不受两组测试查询不同的影响。每种新增的是不同标本/完全序列连通组，不能将完全重复序列当新增独立证据。
本轮只选择一次固定嵌套参考组合，没有重复多次参考抽样；增加数量也改变参考组成，不能将该单次结果当成总体数量效应。

## 预先固定的数据

- 协议种子2026120901，训练和新验证前固定；协议SHA-256 `{training['protocol_sha256']}`。
- 从上一轮校准60个已知物种中保留36个具有至少5个独立连通组的物种，另外保留原30个真实未知物种。
- 旧已知查询组不变，原两个参考原样保留，再按固定哈希加入两个与所有查询独立的参考组。校准960条查询，来自96个来源组。
- 新验证排除原100物种划分、180物种开发面板及上一轮70物种新验证涉及的全部属，共排除{len(panel['excluded_genera'])}个属。
- 哈希选择20个属各1已知＋1同属未知，10个属各1已知，10个只有一个合格物种的属各1新属未知。已知需至少5组，未知需至少3组。
- 新验证40个新属，30个已知与30个未知物种，共90个查询来源组；已知各1组、未知各2组。
- 每来源全长无扰动，加100/200/400 bp各0%/1%/3%替换，每长度1窗口。新验证900条：300已知、600未知，不是900个独立标本。
- 校准与验证查询的属、物种、标本、完整序列组及衍生完全序列组均无重叠；全部参考与查询的完整连通组亦不重叠。
- 共享固定参考覆盖66个已知物种，2组库132条、4组库264条；参考注释物种可参与检索，分离的是查询属，不是全部参考分类单元信息。
- 校准未知的“同属/新属”类别按实际保留参考重新计算；已知物种至少5组的选择产生参考丰富物种偏差，结论不能直接推广到稀疏物种。

两套数据库分别真实建库与BLAST检索，没有从4组结果中过滤模拟2组库，避免数据库大小影响E-value筛选带来的混淆。

## 多参考证据和训练

基础6项与上一轮相同。10项参考证据推广为使用全部n个参考：可比位置要求n个参考均有ACGT，
种内变异为多个观察状态，固定位置为所有参考同一状态，区分位点要求两个候选物种各自在全部参考中固定且彼此不同。
2组实现已在全部1860条校准/验证查询上与上一轮函数逐项一致；新增参考变异的合成例子、缺失比对、反向链和缺口亦已检查。
这些是有限参考下的观察位点，不是已证明物种普遍固定的生物标记。

每套库各训练基础/证据逻辑回归和基础/证据随机森林，共8个最终模型、24次属分组交叉验证拟合。
逻辑回归C=1、max_iter=2000，训练折内无权标准化；分类器使用已知/未知各一半、各物种等权的预算。
森林200棵树、深度6、叶子至少5，两参考规模使用相同随机种子。所有臂拟合相同960条原始查询，不使用模拟物种移除难例。
最高候选随参考库改变，因此二分类监督目标“最高候选是否正确”按各库检索结果生成；原始查询真值始终相同。
内层3折按属并按已知/未知组成分层，两规模共用折映射；标准化和模型仅拟合内层训练行。

两规模校准唯一正确检索上限分别为{training['calibration_ceilings']['2']:.2%}和{training['calibration_ceilings']['4']:.2%}。
共同保留率约束是较低上限的95%，即{training['common_known_correct_floor']:.2%}，防止给某规模更宽松的操作条件。
各模型仅在相同校准案例的属外OOF分数上，从0到1每0.01选择最大平衡效用的阈值；各库另调固定一致率/覆盖度规则。
全部8个模型、阈值及哈希落盘后才评分新验证。验证后没有调整模型、特征或阈值。

| 模型 | 接受分数阈值 | OOF已知正确率 | OOF未知误接收率 |
|---|---:|---:|---:|
{threshold_table}

两模型的分数没有做概率校准，不能将阈值数值本身跨模型比较为“更自信”或“更保守”。校准保留率不保证验证保留率。
所有方法共享无命中和跨物种最高分并列要求复核的规则。

## 完整新验证对照

平衡效用＝0.5×已知正确分配率＋0.5×未知拒绝率，均按物种宏平均。
已知各10条、未知各20条，所以各状态内微平均等于物种宏平均，但总体已知/未知权重仍各一半。

| 方法 | 每物种参考组数 | 已知正确 | 已知正确率 | 未知误接收 | 未知误接收率 | 平衡效用 |
|---|---:|---:|---:|---:|---:|---:|
{chr(10).join(table)}

![配对参考数量对照](comparison.png)

原95%一致率/80%覆盖度规则和各库调优规则在本次输出相同，完整12臂均保存在summary.json。
已接受的已知查询在本面板中均未错分，仍有已知查询需要复核，未知也仍会误认；不能据此宣称100%准确。

## 配对变化和预先声明比较

将2组增加到4组时，同一查询的决定变化如下：

| 模型 | 新增已知正确 | 失去已知正确 | 阻止未知误认 | 新增未知误认 |
|---|---:|---:|---:|---:|
{change_table}

主要比较是基础随机森林4组减2组。平衡效用差{100*primary['balanced_utility_difference']:.3f}个百分点，95%区间
[{100*primary['percentile_interval_95'][0]:.3f}, {100*primary['percentile_interval_95'][1]:.3f}]；已知正确率差0，未知拒绝率提高1.667个百分点。
次要比较是证据逻辑回归4组减2组，效用差{100*secondary['balanced_utility_difference']:.3f}个百分点，区间
[{100*secondary['percentile_interval_95'][0]:.3f}, {100*secondary['percentile_interval_95'][1]:.3f}]。

预先指定交互消融为“4组时证据逻辑回归相对基础逻辑回归的效用差”，减去“2组时相同特征增量”。
该差分的差为{100*interaction['balanced_utility_difference']:.3f}个百分点，区间
[{100*interaction['percentile_interval_95'][0]:.3f}, {100*interaction['percentile_interval_95'][1]:.3f}]，表明本轮证据特征相对基础特征的增量随参考规模改变。
它是模型组别对照，不是单个位点或某种生物机制的因果效应证明。

![预先声明比较区间](intervals.png)

区间为1000次配对属簇bootstrap，分别在20个同属未知属、10个已知单属、10个新属未知属中重采样，同属全部物种、来源和衍生片段共同保留。
已知物种权重为同属组2/3、已知单属组1/3；未知权重为同属组2/3、新属组1/3。差分的差使用同一抽样联合计算。
区间描述当前便利集合的属间抽样不确定性，未做多重比较校正，也不包括参考组合抽样、标签和来源偏差。

## 为什么增加参考不一定改善证据模型

以下是验证后描述性核查，不用于调参：在{shift['queries']}条未知查询中，最高候选不变且两规模种内可比覆盖均为完整查询的有{shift['same_top_and_complete_comparability']}条。
这些查询中，{shift['reference_variation_increased']}条观察到更多参考变异，{shift['query_outside_alleles_decreased']}条的“超出参考观察状态”比例下降。
同样两个候选物种且两规模四/八参考共同覆盖均完整的有{shift['same_candidate_pair_and_complete_comparability']}条，其中{shift['observed_diagnostic_positions_decreased']}条的观察区分位点数下降。

在候选和坐标相同的条件下，增加参考会扩大已观察等位状态集合，也可能使原本两个标本看似固定的位置变为可变。
这与上面的观测一致：未知近缘种也可能更接近新增参考，“超出观察状态”证据更少，原有固定位置的区分证据也可能减少。
模型重新拟合与阈值校准亦同时改变，所以不能把29条新增净误认全部归因于某一特征；需要单因素或重复参考抽样才能进一步归因。
仅参考丰富度增加并未解除单标记、缺失近缘种和有限多样性覆盖的限制。

## 对论文与项目的影响

本轮可报告的贡献是：建立嵌套参考数量、相同查询、共同操作约束和属分组验证的完整对照，并明确参考证据对库组成的敏感性。
基础随机森林在当前新面板获得小幅改善；参考证据逻辑回归的反向结果必须保留，不能只报告最好结果。
现阶段不宜把参考证据模型作为“稳定优于基线”的核心承诺。工程上更适合将稳健基线、证据展示和参考覆盖提示作为待验证的组合，再评估跨来源可靠性。
这不是新算法发明，也没有解决所有未知识别问题。当前未开发Web/API等产品界面。

## 核查与复现

既有33项单元测试通过，本轮{audit['passed']}项审计通过，8个模型重新加载后可逐条复现保存分数与决定。
核查包括完整连通组隔离、2/4嵌套关系、旧校准序列和原参考对保留、全部1860条序列/替换数重建、同一查询真值、共同阈值约束、属外训练、模型与输出哈希、区间及差分的差复现。
旧实验文件保持原哈希；本轮未打开或预测旧最终测试划分查询文件。

主目录 `artifacts/reference_coverage/`：

- `panel_manifest.json`、`reference_membership.tsv`、`queries.tsv`：固定样本、连通组和2/4嵌套关系。
- `ref2/`、`ref4/`：各自真实参考库、BLAST数据库、完整命中及校准/验证特征。
- `training_manifest.json`、`models/*.joblib`、`*_oof.tsv`、`*_threshold_grid.tsv`：8个真实模型与共同操作约束。
- `summary.json`、`validation_decisions.tsv`、`per_species.tsv`、`per_scenario.json`：完整12臂结果。
- `diagnosis.json`、`paired_changed_decisions.tsv`、`unknown_errors.tsv`、`audit.json`：配对变化、参考特征变化及审计。
- `runner_snapshot.py`：执行代码快照，SHA-256 `{training['runner_sha256']}`。

环境使用 `requirements-experiments.lock.txt`，需要已有上一轮固定校准文件。从尚无本轮输出的工作区依次执行：

```powershell
.\\.venv\\Scripts\\python.exe experiments/reference_coverage.py prepare
.\\.venv\\Scripts\\python.exe experiments/reference_coverage.py search
.\\.venv\\Scripts\\python.exe experiments/reference_coverage.py train
.\\.venv\\Scripts\\python.exe experiments/reference_coverage.py evaluate
.\\.venv\\Scripts\\python.exe experiments/validate_reference_coverage.py
.\\.venv\\Scripts\\python.exe experiments/summarize_reference_coverage.py
```

完成结果会阻止覆盖。BLAST需普通本机临时目录，以避开本环境沙箱特殊路径导致的NCBI库错误。
数据仍为CSIRO海鱼COI参考集v3，DOI 10.25919/8haz-aa91，CC BY4.0，署名与处理说明沿用README。
所有结果仍来自同一已清洗集合；原作者标签、排除跨物种完全相同序列、便利物种选择、单窗口和替换模拟均限制结论，不是外部验证。
"""
(root / "results.md").write_text(report, encoding="utf-8")
figure_dir = Path("docs/figures")
figure_dir.mkdir(exist_ok=True)
for name in ["comparison", "intervals"]:
    for extension in ["png", "svg"]:
        shutil.copyfile(root / f"{name}.{extension}", figure_dir / f"reference_coverage_{name}.{extension}")
report = report.replace("](comparison.png)", "](figures/reference_coverage_comparison.png)").replace("](intervals.png)", "](figures/reference_coverage_intervals.png)")
Path("docs/reference_coverage_report.md").write_text(report, encoding="utf-8")
save_json(Path("reports/reference_coverage_summary.json"), {**summary, "training": training, "protocol": panel["protocol"], "audit": audit, "diagnosis": diagnosis})
print(json.dumps({"report": "docs/reference_coverage_report.md", "paired_changes": paired, "unknown_feature_shifts": shift}, indent=2))
