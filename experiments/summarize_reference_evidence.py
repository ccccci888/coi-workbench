"""Complete comparison and post-validation descriptive analysis; no training or threshold changes."""
from collections import Counter, defaultdict
from pathlib import Path
import json
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import reference_evidence as research
from fishbarcode.data import save_json, write_tsv


root = research.ROOT
read = research.read
summary = read(root / "summary.json")
training = read(root / "training_manifest.json")
panel = read(root / "panel_manifest.json")
audit = read(root / "audit.json")
assert not audit["failed"]
cases = {row["query_id"]: row for row in read(root / "validation.json")}
decisions = research.tsv(root / "validation_decisions.tsv")
by_method = defaultdict(dict)
for row in decisions:
    row["assigned_species"] = row["assigned_species"] or None
    by_method[row["method"]][row["query_id"]] = row
order = ["rule_tuned", "lr_base", "lr_old_local", "lr_within", "lr_evidence", "rf_base", "rf_evidence"]
labels = {"rule_transferred": "原95%/80%规则", "rule_tuned": "新校准调优规则", "lr_base": "逻辑回归：基础6项",
          "lr_old_local": "逻辑回归：基础＋旧局部6项", "lr_within": "逻辑回归：基础＋种内5项",
          "lr_evidence": "逻辑回归：基础＋种内及位点10项", "rf_base": "随机森林：基础6项", "rf_evidence": "随机森林：基础＋种内及位点10项"}
comparison_table = "\n".join(f"| {labels[name]} | {summary['validation'][name]['known_correct_assignments']}/400 | "
                             f"{summary['validation'][name]['known_correct_assignment_rate_macro_species']:.2%} | {summary['validation'][name]['unknown_false_assignments']}/600 | "
                             f"{summary['validation'][name]['unknown_false_assignment_rate_macro_species']:.2%} | {summary['validation'][name]['balanced_utility']:.4f} |" for name in order)
write_tsv(root / "comparison_table.tsv", [{"method": name, **{key: value for key, value in summary["validation"][name].items() if not isinstance(value, dict)}} for name in order])
error_rows, error_summary = [], {}
for name, output in by_method.items():
    for identifier, row in output.items():
        if row["known_status"] != "unknown" or row["assigned_species"] is None:
            continue
        source = cases[identifier]
        error_rows.append({"method": name, "query_id": identifier, "parent_id": row["parent_id"], "true_species": row["species"],
                           "assigned_species": row["assigned_species"], "same_genus": row["assigned_species"].split()[0] == source["genus"],
                           "scenario": row["scenario"], **source["features"]})
    selected = [row for row in error_rows if row["method"] == name]
    error_summary[name] = {"errors": len(selected), "affected_species": len({row["true_species"] for row in selected}),
                           "same_genus_errors": sum(row["same_genus"] for row in selected),
                           "errors_by_species": dict(sorted(Counter(row["true_species"] for row in selected).items())),
                           "errors_by_scenario": dict(sorted(Counter(row["scenario"] for row in selected).items())),
                           "errors_identity_at_least_99_percent": sum(row["top_identity"] >= 0.99 for row in selected)}
write_tsv(root / "unknown_errors.tsv", error_rows)
paired_changes = {}
for comparator in ["lr_base", "lr_within", "lr_old_local", "rule_tuned"]:
    changes = Counter()
    species_changes = defaultdict(lambda: Counter())
    for identifier, a in by_method["lr_evidence"].items():
        b = by_method[comparator][identifier]
        if a["known_status"] == "known":
            correct_a, correct_b = a["assigned_species"] == a["species"], b["assigned_species"] == b["species"]
            changes["known_correct_gained"] += int(correct_a and not correct_b)
            changes["known_correct_lost"] += int(correct_b and not correct_a)
        else:
            accepted_a, accepted_b = a["assigned_species"] is not None, b["assigned_species"] is not None
            prevented, added = int(accepted_b and not accepted_a), int(accepted_a and not accepted_b)
            changes["unknown_errors_prevented"] += prevented
            changes["unknown_errors_added"] += added
            species_changes[a["species"]]["prevented"] += prevented
            species_changes[a["species"]]["added"] += added
    paired_changes[comparator] = {"counts": dict(changes), "changed_unknown_species": {species: dict(values) for species, values in species_changes.items() if any(values.values())}}
feature_support = {}
for status in ["known", "unknown"]:
    selected = [row for row in cases.values() if row["known_status"] == status]
    feature_support[status] = {"queries": len(selected), "two_reference_overlap_at_least_80_percent": sum(row["features"]["within_reference_overlap"] >= .8 for row in selected),
                               "queries_with_observed_distinguishing_positions": sum(row["features"]["observed_diagnostic_site_count"] > 0 for row in selected)}
congeneric_unknown = [row for row in cases.values() if row["unknown_stratum"] == "congeneric_unknown"]
same_genus_runner = sum(len(row["prediction"]["candidates"]) >= 2 and row["prediction"]["candidates"][0]["genus"] == row["prediction"]["candidates"][1]["genus"] for row in congeneric_unknown)
top_is_query_genus = sum(row["prediction"]["candidates"][0]["genus"] == row["genus"] for row in congeneric_unknown)
descriptive = {"errors": error_summary, "paired_changes": paired_changes, "feature_support": feature_support,
               "congeneric_unknown_queries": len(congeneric_unknown), "congeneric_unknown_with_same_genus_reference_runner": same_genus_runner,
               "congeneric_unknown_top_candidate_in_query_genus": top_is_query_genus,
               "note": "Descriptions after validation, not thresholds or conditions for retuning."}
save_json(root / "error_analysis.json", descriptive)

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "svg.fonttype": "none"})
plot_labels = ["Tuned rule", "LR base", "LR old local", "LR within", "LR evidence", "RF base", "RF evidence"]
colors = ["#64748b", "#93c5fd", "#60a5fa", "#818cf8", "#4f46e5", "#34d399", "#059669"]
fig, axes = plt.subplots(1, 2, figsize=(14, 5.2), layout="constrained")
for ax, metric, title in [(axes[0], "known_correct_assignment_rate_macro_species", "Known correct assignment: higher is better"),
                         (axes[1], "unknown_false_assignment_rate_macro_species", "Unknown false assignment: lower is better")]:
    values = [100 * summary["validation"][name][metric] for name in order]
    bars = ax.bar(plot_labels, values, color=colors)
    ax.bar_label(bars, labels=[f"{value:.2f}%" for value in values], padding=4, fontsize=9)
    ax.set_ylim(0, 107 if ax is axes[0] else 27)
    ax.set_ylabel("Macro-average across species (%)")
    ax.set_title(title, fontsize=11)
    ax.tick_params(axis="x", rotation=27)
    ax.yaxis.grid(alpha=.2)
    ax.set_axisbelow(True)
fig.suptitle("Reference-evidence experiment: 40 new known + 30 new unknown species\n40 held-out query genera; 100 parents / 1,000 derived queries", fontsize=13)
for extension in ["png", "svg"]:
    fig.savefig(root / f"comparison.{extension}", dpi=180)
plt.close(fig)
fig, ax = plt.subplots(figsize=(9, 3.8), layout="constrained")
interval_order = ["primary_evidence_vs_base", "ablation_diagnostic_increment", "secondary_vs_rule"]
interval_labels = ["Primary: LR evidence - LR base", "Ablation: LR evidence - LR within", "Secondary: LR evidence - tuned rule"]
for i, key in enumerate(interval_order):
    point = 100 * summary["comparisons"][key]["balanced_utility_difference"]
    lower, upper = [100 * value for value in summary["comparisons"][key]["percentile_interval_95"]]
    ax.errorbar(point, i, xerr=[[point - lower], [upper - point]], fmt="o", capsize=5, color="#4f46e5" if i < 2 else "#64748b")
ax.set_yticks(range(3), interval_labels)
ax.invert_yaxis()
ax.axvline(0, color="#94a3b8", linestyle="--")
ax.set_xlabel("Balanced utility difference (percentage points); positive favors LR evidence")
ax.set_title("Prespecified comparisons: paired genus-cluster percentile 95% intervals\n1,000 stratified draws; within one collection", fontsize=11)
ax.xaxis.grid(alpha=.2)
for extension in ["png", "svg"]:
    fig.savefig(root / f"intervals.{extension}", dpi=180)
plt.close(fig)

primary = summary["comparisons"]["primary_evidence_vs_base"]
ablation = summary["comparisons"]["ablation_diagnostic_increment"]
secondary = summary["comparisons"]["secondary_vs_rule"]
changes = paired_changes["lr_base"]["counts"]
change_table = "\n".join(f"| {species} | {values['prevented']} | {values['added']} |" for species, values in paired_changes["lr_base"]["changed_unknown_species"].items())
threshold_table = "\n".join(f"| {labels[name]} | {item['threshold']:.2f} | {item['oof']['known_correct']:.2%} | {item['oof']['unknown_false']:.2%} |" for name, item in training["models"].items())
report = f"""# 进一步研究：参考种内变化与查询区分位点证据

## 核心结果

本轮提出并实现10项新的参考证据特征，实际训练6个最终验真模型及18个按属交叉验证模型。新验证集包含70个此前未使用物种、40个新属。
主要比较预先指定为“逻辑回归：基础＋参考证据”与同一逻辑回归的基础特征版。
未知误接收由134/600降为95/600，净减少39条；已知正确由394/400降为393/400，净减少1条。
平衡效用提高{100*primary['balanced_utility_difference']:.3f}个百分点，配对属簇bootstrap 95%区间[{100*primary['percentile_interval_95'][0]:.3f}, {100*primary['percentile_interval_95'][1]:.3f}]个百分点。
这支持当前面板内相对基础逻辑回归的局部收益。

同时，参考证据模型与旧局部特征逻辑回归的平衡效用相同，均为0.9121；新模型也未超过新调优规则或普通随机森林。
因此不能写作“新方法整体优于已有方法”，也不能据此认定已经形成算法创新。第一次有正向主要比较结果，并不等于所有对照均成功。

## 文献边界与研究假设

根据文献，利用距离阈值减少参考库缺种时的误认已有研究，例如Sonet等的
[Adhoc](https://doi.org/10.3897/zookeys.365.6034)会为特定参考库估计距离阈值。
利用诊断性字符进行DNA条形码识别也已有工具，例如
[CAOS](https://doi.org/10.1111/j.1755-0998.2008.02235.x)。所以“种内差异阈值”或“区分位点”本身不能当作本项目发明。
参考覆盖不足可能低估种内遗传多样性，见
[Incomplete estimates of genetic diversity within species: Implications for DNA barcoding](https://pmc.ncbi.nlm.nih.gov/articles/PMC6406011/)。

本项目实际检验的是一个具体组合：对当前查询覆盖区域，使用同种两个独立参考组与前两候选物种的已观察区分位点，生成可审查的证据特征，学习接受或复核。
它是BLAST之后的二分类验真器；不是直接从DNA训练的多类神经网络，也没有证明查询属于新物种。

## 这轮新增了什么

基础6项沿用查询长度、一致率、覆盖度、每碱基bit score、候选物种间距、是否有第二候选。

种内证据5项：

1. 最高候选物种两个参考在查询坐标上均可比较的位置占比。
2. 两个参考在可比位置的变异比例。
3. 查询碱基不在这两个参考已观察等位状态中的比例。
4. 两参考一致的固定位置上，查询与参考不一致的比例。
5. 超出已观察状态的位点数除以“参考变异位点数＋1”，上限100。

区分位点证据5项：

1. 两个候选各自的两个参考均一致、两物种状态不同的已观察位点数。
2. 这类位点在四参考共同可比较位置中的比例。
3. 查询在这些位点支持最高候选参考状态的比例。
4. 查询在这些位点支持第二候选参考状态的比例。
5. 四参考共同可比较位置对查询的覆盖比例。

坐标由HSP投影到原始正向查询，处理反向链、缺口和非ACGT状态。缺少所需参考重叠时相应证据为0，并有可比覆盖特征反映缺失。
特征函数不接收真实物种、已知/未知状态、噪声率、折号或片段场景。种内变化和区分位点均是当前有限参考的观察结果，不是物种普遍固定特征。

## 数据与预先冻结流程

- 种子2026120704，协议在新检索和结果产生前保存，SHA-256 `{training['protocol_sha256']}`。
- 校准复用上一轮的1200条原始校准查询：45个查询属，60个已知、30个未知物种；上一轮验证不参与拟合或阈值选择。
- 新验证排除原100物种划分涉及的属，以及上一轮180物种面板的全部属。
- 新选20个属各1已知＋1同属未知，10个属各2已知，另10个只有一个合格物种的属各取1未知。选择只依据独立组数和固定哈希，不依据识别结果。
- 每个已知物种2个独立标本/完全序列连通组作参考、1个作查询；每个未知物种2组作查询，完全不进入参考。
- 共享参考为校准已知60种与新验证已知40种，共200条、100种。只使用原校准属对应的旧参考，旧验证属的参考未带入本轮。
- 新验证100个查询来源组，生成1000条查询，其中已知400条、未知600条。全长无扰动，加100/200/400 bp各0%/1%/3%替换，每长度1窗口；校准查询逐条原样复制。
- 校准与新验证查询的属、物种、标本、完整序列组、衍生完全序列组分离；共享参考的注释物种可用于检索，不宣称整个系统对参考分类单元完全不可见。
- 校准内部3折按属分组；本轮所有模型使用相同1200条原始样本，不加入上一轮未稳定获益的物种移除难例。
- 全部6个最终模型、标准化参数、阈值和哈希保存后，才对新验证评分。验证后没有调模型、阈值或特征。

本轮同属未知类别每属仅一个参考物种，上一轮同属未知类别每属有两个参考物种；参考库和物种也改变。
因此不要直接把不同轮次的误认百分比当成同一任务的升降。跨轮结果都应与各自同面板的对照比较。

## 模型与校准

逻辑回归C=1、max_iter=2000，训练折内无权标准化，分类器使用按物种平衡的权重（已知/未知各一半）；
随机森林200棵树、深度6、叶子至少5。基础、旧局部、种内、完整证据的逻辑回归均使用相同设置；另设基础和完整证据随机森林。
模型并非随机分数：所有系数/已拟合树、OOF分数、操作阈值、模型文件和保存重载检查已保留。

共同校准的唯一正确检索上限为{training['calibration_ceiling']:.2%}，操作约束为其95%，即{training['known_correct_floor']:.3%}已知正确。
在同一1200条校准的属外OOF分数上，从0到1每0.01搜索阈值，最大化平衡效用；这不保证验证集也满足同一条件。

| 模型 | 接受分数阈值 | OOF已知正确率 | OOF未知误接收率 |
|---|---:|---:|---:|
{threshold_table}

网格调优规则仍选中一致率{training['rules']['rule_tuned']['identity']:g}%、覆盖度{100*training['rules']['rule_tuned']['coverage']:g}%，与原95%/80%规则输出相同。
所有方法共享跨物种最高分并列及无命中要求复核的保护，不能把这部分规则收益算作新模型收益。模型接受分数不是校准概率。

## 全部主要对照

平衡效用＝0.5×已知物种正确分配率＋0.5×未知物种拒绝率，均为物种宏平均。
本轮每个已知物种10条、每个未知物种20条，所以各状态内部微平均恰好与物种宏平均一致；总查询数不是独立生物样本数。

| 方法 | 已知正确 | 已知正确率 | 未知误接收 | 未知误接收率 | 平衡效用 |
|---|---:|---:|---:|---:|---:|
{comparison_table}

![同面板全部对照](comparison.png)

所有方法在当前面板中已接受的已知查询均无错分，未知误接收仍然存在，不能称系统100%准确。
验证中唯一正确检索上限为{summary['validation_retrieval_ceiling']:.2%}，这是当前检索配置的经验上限，不是生物学鉴定极限。

## 主要比较、消融与不确定性

预先指定的主要比较：完整证据逻辑回归减基础逻辑回归。
平衡效用差{100*primary['balanced_utility_difference']:.3f}个百分点，95%区间[{100*primary['percentile_interval_95'][0]:.3f}, {100*primary['percentile_interval_95'][1]:.3f}]。
同一批查询中，完整证据相对基础模型新增正确已知{changes['known_correct_gained']}条，失去{changes['known_correct_lost']}条；
阻止未知误接收{changes['unknown_errors_prevented']}条，同时新增未知误接收{changes['unknown_errors_added']}条。

预先指定消融：完整证据减仅种内证据。
平衡效用差{100*ablation['balanced_utility_difference']:.3f}个百分点，95%区间[{100*ablation['percentile_interval_95'][0]:.3f}, {100*ablation['percentile_interval_95'][1]:.3f}]。
仅加种内证据时未知误接收131条，完整证据为95条；本轮增量主要来自已观察区分位点这组特征，不能只凭训练系数解释因果。

预先指定次要比较：完整证据减新调优规则。
平衡效用差{100*secondary['balanced_utility_difference']:.3f}个百分点，95%区间[{100*secondary['percentile_interval_95'][0]:.3f}, {100*secondary['percentile_interval_95'][1]:.3f}]，区间跨0。

![预先指定比较的区间](intervals.png)

区间为1000次配对属簇bootstrap，分别在同属未知属20、已知成对属10、新属未知属10中重采样；每次同属全部物种、来源和片段共同保留。
已知类两种属类别的物种权重各一半，未知类同属/新属物种权重分别为2/3、1/3。这样保留已知/未知的同属关联，而不将1000条片段当独立观察。
这些百分位区间描述单一便利集合的抽样不确定性，未做多重比较校正，也没有涵盖来源偏差、标签偏差、模型开发史等全部不确定性。

完整证据与旧局部特征逻辑回归的平衡效用完全相同：新方案多保留2个正确已知，同时多误接收3个未知。
基础随机森林的平衡效用更高，但它接受已知更少。因此目前可以说“特征组相对基础逻辑回归有增量证据”，不能说“最优模型”或“普遍优于强基线”。

## 收益来自哪些物种，仍有哪些难题

相对基础逻辑回归的逐物种未知变动如下，避免只看总计：

| 未知物种 | 阻止误接收 | 新增误接收 |
|---|---:|---:|
{change_table}

完整证据的95条未知误接收全部为同属近缘物种；同属未知误接收率为23.75%，新属未知为0%。
基础模型对应33.50%和0%。仍有{error_summary['lr_evidence']['errors_identity_at_least_99_percent']}条误接收的一致率至少99%，说明高相似度与参考支持都不能独自排除缺失的近缘未知。

新验证同属未知的{len(congeneric_unknown)}条查询中，前两候选参考物种同属的有{same_genus_runner}条。
其中最高候选与查询真实物种同属的有{top_is_query_genus}条。该类别每属只有一个参考物种，所以在这{top_is_query_genus}条中第二名必然来自其他属；其余查询的候选属关系也可能不同。
本轮“区分位点”是已观察前两参考候选之间的区别，**不是查询与真实未知物种之间的区分位点**。
这是解释收益与限制的重要条件：未知物种不在库内，参考证据无法直接显示它与候选的真正种间差异。
每物种仅2个独立参考组，还不能覆盖种内多样性；HSP条件下的差异也不是完整多序列全局比对结果。

## 可以写入论文或项目的贡献

可以如实描述：实现了查询覆盖区域内的参考变化和成对区分证据提取；进行了同模型消融、属分组验证、同属未知专项评价，保留可复现模型与负结果。
相对基础逻辑回归出现了已验证的单集合增量，但相对旧局部特征和强基线仍无优势，算法新颖性未建立。
若后续做工程产品，这些证据可用于解释“为何接受、为何需要复核”，解释价值与识别指标提升应分别验证。当前仍未开发产品界面。

建议下一项研究优先检验参考代表性与证据可靠性：为可用物种增加独立参考、比较至少两个采样规模，并用独立来源或新的属验证。
原最终测试集在方法选择结束前继续保留；本轮已经查看的1000条查询不能在继续调参后再宣称独立验证。

## 核查、文件与复现

既有33项单元测试通过；本轮{audit['passed']}项审计通过，6个模型重新加载后可逐条复现接受分数与决定。
检查包括反向链/缺口投影、合成位点例子、参考顺序不变性、歧义状态、2200条序列与替换数重建、内外层属分离、阈值约束、训练标准化、旧实验哈希与配对bootstrap。
旧最终测试文件未被本轮实验/审计脚本加载，未产生其预测指标。

主目录 `artifacts/reference_evidence/`：

- `protocol_snapshot.json`、`panel_manifest.json`、`membership.tsv`、`queries.tsv`：预先方案、来源和固定划分。
- `search/run.json`、`search/hits.tsv`：完整检索及参数版本。
- `calibration.json`、`validation.json`、`feature_manifest.json`：特征与哈希。
- `training_manifest.json`、`models/*.joblib`、`*_oof.tsv`、`*_threshold_grid.tsv`：真实模型及校准过程。
- `summary.json`、`validation_decisions.tsv`、`per_species.tsv`、`per_scenario.json`：完整结果。
- `error_analysis.json`、`unknown_errors.tsv`、`audit.json`、图表：错误与检查。
- `runner_snapshot.py`：执行代码快照，SHA-256 `{training['runner_sha256']}`。

依赖安装用 `requirements-experiments.lock.txt`，从尚无本轮输出的工作区依次运行（已有完成结果会阻止覆盖）：

```powershell
.\\.venv\\Scripts\\python.exe experiments/reference_evidence.py prepare
.\\.venv\\Scripts\\python.exe experiments/reference_evidence.py search
.\\.venv\\Scripts\\python.exe experiments/reference_evidence.py train
.\\.venv\\Scripts\\python.exe experiments/reference_evidence.py evaluate
.\\.venv\\Scripts\\python.exe experiments/validate_reference_evidence.py
.\\.venv\\Scripts\\python.exe experiments/summarize_reference_evidence.py
```

需要已有上一轮固定校准文件。BLAST在普通本机临时目录运行，以避开本环境沙箱特殊路径的NCBI库错误。
数据仍来自CSIRO海鱼COI参考集v3，[DOI 10.25919/8haz-aa91](https://doi.org/10.25919/8haz-aa91)，CC BY4.0，使用署名同项目README；已做清洗、子集选择和替换模拟。
同一集合、便利物种子集、清洗隔离跨物种完全相同序列、有限参考与作者标签均限制结论，不是外部采样验证。
"""
(root / "results.md").write_text(report, encoding="utf-8")
figure_dir = Path("docs/figures")
figure_dir.mkdir(exist_ok=True)
for name in ["comparison", "intervals"]:
    for extension in ["png", "svg"]:
        shutil.copyfile(root / f"{name}.{extension}", figure_dir / f"reference_evidence_{name}.{extension}")
doc_report = report.replace("](comparison.png)", "](figures/reference_evidence_comparison.png)").replace("](intervals.png)", "](figures/reference_evidence_intervals.png)")
Path("docs/reference_evidence_report.md").write_text(doc_report, encoding="utf-8")
save_json(Path("reports/reference_evidence_summary.json"), {**summary, "training": training, "audit": audit,
                                                          "descriptive_analysis": descriptive, "protocol": panel["protocol"]})
print(json.dumps({"report": "docs/reference_evidence_report.md", "paired_changes_vs_base": changes,
                  "changed_unknown_species": paired_changes["lr_base"]["changed_unknown_species"],
                  "feature_support": feature_support, "congeneric_unknown_same_genus_runner": same_genus_runner}, indent=2))
