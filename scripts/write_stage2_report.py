"""Generate the stage-two report and standalone figures from actual saved results."""
from collections import defaultdict
import csv
from importlib.metadata import version
import json
from pathlib import Path
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from fishbarcode.data import save_json, write_tsv

ROOT = Path("artifacts/stage2")
analysis = ROOT / "analysis"
summary = json.loads((analysis / "summary.json").read_text(encoding="utf-8"))
package = json.loads((analysis / "policies.json").read_text(encoding="utf-8"))
manifest = json.loads((ROOT / "benchmark/manifest.json").read_text(encoding="utf-8"))
with (analysis / "decisions.tsv").open(encoding="utf-8", newline="") as handle:
    decisions = list(csv.DictReader(handle, delimiter="\t"))
with (analysis / "validation_by_scenario.tsv").open(encoding="utf-8", newline="") as handle:
    scenario_rows = list(csv.DictReader(handle, delimiter="\t"))

Path("reports").mkdir(exist_ok=True)
save_json(Path("reports/stage2_summary.json"), summary)
save_json(Path("reports/stage2_policies.json"), package)
save_json(Path("reports/stage2_protocol.json"), manifest["protocol"])
shutil.copyfile(analysis / "validation_by_scenario.tsv", "reports/stage2_validation_by_scenario.tsv")

fixed_rows = [row for row in decisions if row["method"] == "fixed" and row["fold"] == "validation"]
species_groups = defaultdict(list)
for row in fixed_rows:
    if row["known_status"] == "unknown":
        species_groups[row["species"]].append(row)
species_rows = [{"species": name, "stratum": rows[0]["unknown_stratum"],
                 "parents": len({row["parent_id"] for row in rows}), "queries": len(rows),
                 "false_assignments": sum(bool(row["assigned_species"]) for row in rows),
                 "false_assignment_rate": sum(bool(row["assigned_species"]) for row in rows) / len(rows)}
                for name, rows in sorted(species_groups.items())]
write_tsv(Path("reports/stage2_unknown_species.tsv"), species_rows)
failures = [row for row in fixed_rows if row["assigned_species"] and row["assigned_species"] != row["species"]]
write_tsv(Path("reports/stage2_failure_cases.tsv"), failures)

methods = ["top1", "fixed", "evidence", "length_aware"]
labels = ["Top-1", "Fixed thresholds", "Evidence gates", "Length-aware"]
colors = ["#64748b", "#2563eb", "#0f766e", "#a855f7"]
validation = {method: summary["results"][method]["validation"] for method in methods}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.spines.top": False,
                     "axes.spines.right": False, "svg.fonttype": "none"})
figures = Path("docs/figures")
figures.mkdir(parents=True, exist_ok=True)
fig, axes = plt.subplots(1, 2, figsize=(12, 5), layout="constrained")
for ax, key, title, direction in [
    (axes[0], "known_correct_assignment_rate_macro_species", "Known species: correct assignment", "Higher is better"),
    (axes[1], "unknown_false_assignment_rate_macro_species", "Unknown species: false assignment", "Lower is better"),
]:
    values = [100 * validation[method][key] for method in methods]
    bars = ax.bar(labels, values, color=colors, width=0.65)
    ax.bar_label(bars, labels=[f"{value:.2f}%" for value in values], padding=4, fontsize=10)
    ax.set_ylim(0, 112)
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.set_ylabel("Macro-average across species (%)")
    ax.set_title(title + "\n" + direction, fontsize=12)
    ax.tick_params(axis="x", labelrotation=18)
    ax.yaxis.grid(True, alpha=0.2)
    ax.set_axisbelow(True)
fig.suptitle("Internal development validation: 40 known and 4 unknown species\n600 queries derived from 60 original specimens", fontsize=13)
for extension in ["png", "svg"]:
    fig.savefig(figures / f"stage2_validation_comparison.{extension}", dpi=180)
plt.close(fig)

fig, axes = plt.subplots(2, 3, figsize=(13, 7), layout="constrained")
for column, error in enumerate([0, 1, 3]):
    for method, label, color in zip(methods[:2], labels[:2], colors[:2]):
        for row_index, key in enumerate(["known_correct_assignment_rate_macro_species", "unknown_false_assignment_rate_macro_species"]):
            values = [100 * float(next(row[key] for row in scenario_rows
                                      if row["method"] == method and row["scenario"] == f"{length}_sub{error:02d}"))
                      for length in [100, 200, 400]]
            axes[row_index, column].plot([100, 200, 400], values, marker="o", label=label, color=color, linewidth=2)
    axes[0, column].set_title(f"Added substitutions: {error}%")
    for row_index in [0, 1]:
        axes[row_index, column].set_ylim(-3, 105)
        axes[row_index, column].set_xticks([100, 200, 400])
        axes[row_index, column].set_xlabel("Fragment length (bp)")
        axes[row_index, column].grid(alpha=0.2)
axes[0, 0].set_ylabel("Known: correct assignment (%)")
axes[1, 0].set_ylabel("Unknown: false assignment (%)")
axes[0, 0].legend(loc="lower right")
fig.suptitle("Development validation by simulated fragment condition\nEvidence and length-aware rules coincide with Fixed in this experiment", fontsize=13)
for extension in ["png", "svg"]:
    fig.savefig(figures / f"stage2_fragment_conditions.{extension}", dpi=180)
plt.close(fig)

method_names = {"top1": "最高分直接分配", "fixed": "固定相似度/覆盖度阈值", "evidence": "增加不同物种分数差距", "length_aware": "长度分组证据策略"}
table = "\n".join(f"| {method_names[method]} | {validation[method]['known_correct_assignment_rate_macro_species']:.2%} | "
                  f"{validation[method]['unknown_false_assignment_rate_macro_species']:.2%} | "
                  f"{validation[method]['known_assignment_coverage_macro_species']:.2%} | "
                  f"{validation[method]['balanced_utility']:.4f} |" for method in methods)
species_table = "\n".join(f"| {row['species']} | {row['stratum']} | {row['parents']} | {row['false_assignments']}/{row['queries']} | {row['false_assignment_rate']:.2%} |"
                          for row in species_rows)
thresholds = package["policies"]["fixed"]["thresholds"]
fixed = validation["fixed"]
no_extra_gain = all(summary["comparisons_to_fixed"][method]["balanced_utility_difference"] == 0
                    for method in ["evidence", "length_aware"])
conclusion = ("本轮没有观察到组合策略相对固定阈值的额外收益。调参选择的分数差距阈值为0，各长度分组均未达到预先约定的2个百分点校准增益，因而三种阈值方法退化为同一规则。"
              if no_extra_gain else "各策略出现差异，需结合验证指标与配对物种重采样区间判断，不能仅凭校准集增益宣称改进。")
ci = summary["comparisons_to_fixed"]["evidence"]["descriptive_percentile_interval_95"]
known_failures = [row for row in failures if row["known_status"] == "known"]
known_failure_parents = len({row["parent_id"] for row in known_failures})
test_results = json.loads(Path("reports/stage2_tests.json").read_text(encoding="utf-8")) if Path("reports/stage2_tests.json").exists() else None
test_text = (f"已执行{test_results['tests_run']}项自动化测试，失败{test_results['failures']}、错误{test_results['errors']}、跳过{test_results['skipped']}。"
             if test_results else "测试结果摘要尚未生成。")

text = f"""# 第二阶段：短片段、模拟替换与保留判断策略实验

本报告由 `scripts/write_stage2_report.py` 从真实运行文件生成。结果仅为开发集内部验证，最终测试集未评估。

## 1. 本阶段结论

固定阈值较强制Top-1减少了本批查询的未知错误分配，但仍有同属近缘未知物种被误判。
{conclusion}

当前不能将“长度与多证据组合”写作已验证优于简单方法的创新。它仍是待改进的实验假设。

## 2. 固定的数据与实验协议

- 沿用第一阶段80个物种、256条参考序列，未重新抽样或改动最终测试集合。
- 仅加载reference、dev_known、dev_unknown。开发原始样本共132条。
- 生成完整无额外错误查询，以及100、200、400 bp片段；各片段添加0%、1%、3%替换，共 {manifest['total_queries']} 条查询。
- 每条原始样本每种长度只取一个固定随机窗口，片段方向也按固定种子选择；1%/3%替换位置嵌套，避免将不同窗口混入错误率比较。
- 保存每条衍生查询的原始Process ID、物种、截取坐标、方向、替换数和分组。
- 按物种划分内部校准/验证集合，所有同物种、同原始样本的衍生查询留在同一侧。
- 校准：720条查询，72个原始样本，40个已知物种、6个未知物种。
- 验证：600条查询，60个原始样本，40个已知物种、4个未知物种。其中未知物种有2种同属近缘、2种库外属。
- 两侧相同衍生序列组数量：{manifest['shared_derived_sequence_groups_across_folds']}。
- 协议与参数网格在本轮检索和评分前写入 `configs/stage2_protocol.json`，快照与SHA-256用于防止静默改变。

只有替换模拟，没有插入删除、测序质量模型或真实短读长数据。1320条查询不等于1320个独立生物样本。

## 3. 规则与调参方法

固定阈值网格：一致率95、97、98、99、99.5、100%；查询覆盖度0.8、0.9、0.95。
证据策略额外比较不同物种间的相对bit score差距0、0.01、0.03、0.05、0.1。
差距定义为（第一物种最佳分数－第二个不同物种最佳分数）/第一分数；未观察到第二候选时不假设差距为无穷大。
长度组为小于150 bp、150—299 bp、300 bp及以上；只有该组校准效用比全局证据规则增加至少0.02才启用独立参数。

选择目标：0.5×已知物种正确分配率＋0.5×未知物种拒绝分配率。先在每个物种内平均，再在已知/未知物种内平均，减少各物种标本数不均衡的影响。
同分时依预先规则优先保留更多正确已知分配，再选更简单、宽松的阈值。
所有参数只在校准物种上选择，并先保存参数包，再计算内部验证指标。

本次固定阈值选择为一致率≥{thresholds['identity_percent']}%、查询覆盖度≥{thresholds['coverage_fraction']:.0%}。
**这不是可推广到所有鱼类的物种边界**，只是这一校准子集和目标函数下的网格选择。
校准集上阈值策略达到100%已知正确分配、0%未知错误分配，验证集明显变差，提示校准物种覆盖不足。

## 4. 内部验证结果

下表已知正确率以所有已知查询为分母，拒绝判断也计入未正确识别；未知错误率按物种宏平均，不以大量拒绝换取表面准确率。

| 方法 | 已知正确分配率 | 未知错误分配率（物种宏平均） | 已知分配覆盖率 | 平衡效用 |
|---|---:|---:|---:|---:|
{table}

![内部验证总体对比](figures/stage2_validation_comparison.png)

固定阈值的原始计数：已知400条查询中正确{fixed['known_correct_assignments']}条、错误{fixed['known_wrong_assignments']}条、未分配{fixed['known_queries'] - fixed['known_assigned_queries']}条；未知200条查询中错误分配{fixed['unknown_false_assignments']}条。
未知按查询直接计算为{fixed['unknown_false_assignment_rate_micro']:.2%}，按物种宏平均为{fixed['unknown_false_assignment_rate_macro_species']:.2%}；二者不同，不能混用分母。

![分长度与替换条件的结果](figures/stage2_fragment_conditions.png)

与固定阈值相比，证据策略的平衡效用差为0，描述性配对物种bootstrap区间为[{ci[0]:.4f}, {ci[1]:.4f}]。该零区间源于最终规则相同，不代表一般意义上的方法等效。
重采样以物种为单位而非模拟片段，重复1000次。验证集未知物种只有4种，该区间不具备充分的外部泛化说服力。

## 5. 失败案例与实际问题

| 未知物种 | 分层 | 原始样本 | 错误分配/查询 | 错误率 |
|---|---|---:|---:|---:|
{species_table}

固定阈值对同属近缘未知物种的宏平均错误率为{fixed['unknown_false_assignment_by_stratum_macro_species']['congeneric_unknown']:.2%}，对库外属为{fixed['unknown_false_assignment_by_stratum_macro_species']['novel_genus_unknown']:.2%}。两类难度不能混成一个“未知检测准确率”。

另外，已知查询的{len(known_failures)}次错误来自{known_failure_parents}个原始样本的100 bp片段及其替换版本：Squalus edmundsi被分配为Squalus albifrons，最高候选跨物种同分，干净片段的一致率甚至达到100%。
这说明高一致率不能单独证明物种唯一性；保留并列证据是产品必须考虑的边界。该问题是内部验证后发现的后续研究方向，尚未据此修改本轮协议或重新包装为独立验证收益。

## 6. 可复用代码与产物

- `stage2-prepare`：冻结片段、模拟替换、来源和内部划分。
- `stage2-search`：共享同一次BLAST检索，缓存与校验原始结果，避免各策略检索参数不同。
- `stage2-analyze`：校准网格、长度组策略、内部验证、配对物种重采样。
- `apply-policy`：将冻结规则应用于相同参考库的已有检索，输出明确的保留判断原因；超出开发评估长度范围的输入保留判断。
- `reports/stage2_policies.json`：冻结参数与参考库哈希。
- `reports/stage2_validation_by_scenario.tsv`：每种场景的结果。
- `reports/stage2_failure_cases.tsv`：错误分配查询，可逐条追溯。
- `reports/stage2_unknown_species.tsv`：各未知物种的原始样本数与错误计数。
- 图表同时提供PNG和SVG；绘图环境matplotlib {version('matplotlib')}。

{test_text}测试覆盖衍生来源与替换数量、同源样本不跨内部集合、禁止用验证行调参、候选物种不重复计票、差距缺失处理、宏平均分母、规则参考库绑定和长度范围提示。

“保留判断”不等于确认新物种；本阶段也未提供已验证的属级回退或校准概率。

## 7. 下一步建议

1. 保留现有固定阈值作为对照，不宣称组合规则已有创新收益。
2. 针对发现的跨物种同分，研究强制保留物种判断及候选共同属证据展示；这是探索性追加方案，必须单独记录。
3. 校准数据增加更密集的近缘物种与参考库缺失情形，不能只在验证集上反复调整阈值。
4. 明确局部条形码不可分性与参考库标签不确定性，避免靠界面展示“高置信度”掩盖问题。
5. 方法与参数真正固定后，再运行仍保留的最终测试集；Web产品基于可追溯证据和审查提示逐步开发。
"""
Path("docs/第二阶段策略验证报告.md").write_text(text, encoding="utf-8")
print("Generated stage2 reports and PNG/SVG figures. No final-test prediction metrics were computed.")
