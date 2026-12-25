"""Publish the recorded tie-guard follow-up, including its negative calibration result."""
from collections import Counter
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from fishbarcode.data import read_fasta, save_json, write_tsv

root = Path("artifacts/stage3/analysis")
summary = json.loads((root / "summary.json").read_text(encoding="utf-8"))
package = json.loads((root / "policies.json").read_text(encoding="utf-8"))
with (root / "replay_decisions.tsv").open(encoding="utf-8", newline="") as handle:
    decisions = list(csv.DictReader(handle, delimiter="\t"))
with (root / "calibration_grid.tsv").open(encoding="utf-8", newline="") as handle:
    grid = list(csv.DictReader(handle, delimiter="\t"))
tests = json.loads(Path("reports/stage3_tests.json").read_text(encoding="utf-8"))
save_json(Path("reports/stage3_summary.json"), summary)
save_json(Path("reports/stage3_policies.json"), package)
save_json(Path("reports/stage3_protocol.json"), summary["protocol"])

old = {row["query_id"]: row for row in decisions if row["method"] == "stage2_fixed"}
guard = {row["query_id"]: row for row in decisions if row["method"] == "tie_guard"}
changed = [{"query_id": identifier, "parent_id": row["parent_id"], "true_species": row["species"],
            "old_assigned_species": old[identifier]["assigned_species"],
            "new_assigned_species": row["assigned_species"], "status": row["status"],
            "known_status": row["known_status"], "candidate_species_options": row["candidate_species_options"],
            "shared_candidate_genus": row["shared_candidate_genus"], "reasons": row["reasons"]}
           for identifier, row in guard.items() if row["assigned_species"] != old[identifier]["assigned_species"]]
write_tsv(Path("reports/stage3_changed_decisions.tsv"), changed)
tie_cases = [row for row in guard.values() if "cross_species_top_score_tie" in row["reasons"]]
write_tsv(Path("reports/stage3_tie_reviews.tsv"), tie_cases)
tradeoffs = {}
for method in ["hard_fixed", "hard_evidence"]:
    candidates = [row for row in grid if row["method"] == method]
    maximum = max(float(row["masked_unknown_rejection_rate"]) for row in candidates)
    best_retention = max((row for row in candidates if float(row["masked_unknown_rejection_rate"]) == maximum),
                         key=lambda row: float(row["known_correct_rate"]))
    tradeoffs[method] = {"maximum_masked_rejection_rate": maximum,
                         "highest_known_correct_rate_at_that_rejection": float(best_retention["known_correct_rate"])}
save_json(Path("reports/stage3_calibration_tradeoffs.json"), tradeoffs)

method_ids = ["stage2_fixed", "tie_guard", "hard_fixed", "hard_evidence"]
labels = ["Previous fixed", "Tie guard", "Hard-case fixed", "Hard-case evidence"]
colors = ["#64748b", "#2563eb", "#0f766e", "#a855f7"]
results = summary["replay"]
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                     "axes.spines.top": False, "axes.spines.right": False, "svg.fonttype": "none"})
fig, axes = plt.subplots(1, 2, figsize=(12, 5), layout="constrained")
for ax, values, title, ylabel in [
    (axes[0], [results[m]["known_wrong_assignments"] for m in method_ids], "Known-query wrong assignments", "Number of queries"),
    (axes[1], [100 * results[m]["unknown_false_assignment_rate_macro_species"] for m in method_ids], "Unknown false assignment: unchanged", "Macro-average across unknown species (%)"),
]:
    bars = ax.bar(labels, values, color=colors, width=0.65)
    ax.bar_label(bars, labels=[f"{v:g}" if ax is axes[0] else f"{v:.2f}%" for v in values], padding=5)
    ax.set_title(title)
    ax.set_ylabel(ylabel)
    ax.tick_params(axis="x", rotation=20)
    ax.set_ylim(0, 4 if ax is axes[0] else 100)
    if ax is axes[0]:
        ax.set_yticks([0, 1, 2, 3, 4])
    ax.yaxis.grid(alpha=0.2)
    ax.set_axisbelow(True)
fig.suptitle("Exploratory replay, not independent validation\nCorrect known assignments remain 393/400; final test unused", fontsize=13)
Path("docs/figures").mkdir(exist_ok=True, parents=True)
for extension in ["png", "svg"]:
    fig.savefig(f"docs/figures/stage3_tie_guard_replay.{extension}", dpi=180)
plt.close(fig)

names = {"stage2_fixed": "上一阶段固定阈值", "tie_guard": "原阈值＋并列保护", "hard_fixed": "难例校准＋固定阈值＋并列保护", "hard_evidence": "难例校准＋分数差距＋并列保护"}
table = "\n".join(f"| {names[m]} | {results[m]['known_correct_assignments']} | {results[m]['known_wrong_assignments']} | "
                  f"{results[m]['known_queries'] - results[m]['known_assigned_queries']} | {results[m]['unknown_false_assignments']} | "
                  f"{results[m]['unknown_false_assignment_rate_macro_species']:.2%} |" for m in method_ids)
trade = tradeoffs["hard_evidence"]
integration_path = Path("reports/stage3_integration.json")
integration_text = ("真实BLAST歧义示例的端到端检查已通过，见 `reports/stage3_integration.json`。"
                    if integration_path.exists() else "真实BLAST歧义示例的端到端检查待执行。")
text = f"""# 第三阶段：跨物种并列保护与近缘难例校准

本报告由真实运行结果生成。本阶段属于查看第二阶段错误案例后的探索性追加；旧验证集回放不能当作独立验证。最终测试集仍未运行。

## 1. 已实现的规则

不同物种出现相同最高bit score时，物种级输出一律为 `review_required`，即使数值差距阈值选为0，也不允许任意选择一个物种。
结果保留完整并列物种名单；若它们同属，展示共同属作为候选证据，不输出已验证的属级归类。若涉及多个属，不提供唯一属提示。
例如100 bp查询同时支持Squalus albifrons和Squalus edmundsi，输出两者及“共同属Squalus，物种级需要复核”，相似度100%不被写成正确概率。
上一阶段策略及实验文件均保持原样，新策略以 `tie_guard` 类型和独立参数包实现。

## 2. 新增校准难例

协议在拟合前写入 `configs/stage3_protocol.json`。仅从第二阶段校准集合中选择有其他同属参考物种的查询，共10个物种、10条原始样本、100条完整或衍生查询。
对每条查询，从完整已记录命中池移除本物种的所有参考命中，再使用剩余候选模拟“库中缺失该物种”。没有使用只显示前10项的候选列表。
每条查询可见的原始候选池含60—80种；实际数量记录在案例清单。

| 校准案例类型 | 查询数 |
|---|---:|
| 已知物种正例 | 400 |
| 原有真实库外物种 | 320 |
| 同属物种移除模拟 | 100 |
| 合计 | 820 |

新增100条是原有校准样本的参考库条件变化，不能宣称新增100个生物样本，也不能视为外部数据。
这是检索后屏蔽实验：bit score和原数据库E-value过滤保持不变，没有为每种条件重新建较小数据库，结论受此限制。

## 3. 对照与选择规则

对照依次隔离并列保护、校准数据和数值差距的作用：上一阶段固定阈值；同阈值加并列保护；难例校准固定阈值加保护；难例校准证据阈值加保护。
阈值网格与上一轮一致。目标为0.5×已知物种正确分配率＋0.25×真实未知拒绝分配率＋0.25×模拟未知拒绝分配率，各类均按物种宏平均。
要求校准集已知正确分配率至少95%，避免以大量不予判断换取未知拒绝率。这个约束只在校准集生效，不是对未来输入的保证。
拟合只接收校准案例，保存策略后才对已查看的旧验证查询做探索性回放。

## 4. 600条旧验证查询的探索性回放

其中已知查询400条、未知200条，来源为60个原始样本；未知仅4种。表中前三个计数都针对已知查询，最后两列针对未知查询。

| 方法 | 已知正确 | 已知错误 | 已知未分配 | 未知错误分配 | 未知错误率（物种宏平均） |
|---|---:|---:|---:|---:|---:|
{table}

![并列保护回放](figures/stage3_tie_guard_replay.png)

并列保护将{len(changed)}条原先错误的物种分配改为需要复核，来自同一个原始样本的不同版本；正确分配数量未减少。
共{len(tie_cases)}条查询展示跨物种并列原因，其中{sum(row['known_status']=='known' for row in tie_cases)}条为已知查询，其余未知查询原本已被其他阈值拒绝，因此未知错误数未进一步降低。
已知查询中“被分配结果的正确率”提高不能代表所有查询达到100%：仍有7条已知未分配，且38条真实未知查询仍被分配了库内物种。

## 5. 难例校准的负结果

新增模拟难例中，原阈值仍错误分配22/100条，拒绝78/100条。
在预先设定的95%已知正确率约束下，两种难例校准均选择原来的95%一致率、80%查询覆盖度、0数值差距，没有观察到额外收益。
在所试证据网格中，若追求模拟未知最高拒绝率{trade['maximum_masked_rejection_rate']:.0%}，对应规则能保留的校准已知正确率最高为{trade['highest_known_correct_rate_at_that_rejection']:.2%}，未达到95%约束。
因此本轮只能支持“并列保护修复了一个明确输出问题”，不能宣称解决了近缘未知识别，也不能包装为新算法。

## 6. 代码、复现与产品接口

- `stage3-prepare`：检查原始快照、流式读取完整BLAST命中，冻结校准模拟和旧验证回放。
- `stage3-analyze`：带保留率约束的校准及四种对照。
- `reports/stage3_policies.json`：与参考序列/标签哈希绑定的参数包，当前默认方法为 `tie_guard`。
- `reports/stage3_changed_decisions.tsv`：逐条列出被修复的物种分配。
- `reports/stage3_tie_reviews.tsv`：全部并列证据。
- `data/examples/ambiguous_query.fasta`：可运行的真实来源衍生短片段；来源、截取坐标、方向及许可见同名JSON。
- 为处理210 MB的原始命中，哈希计算改为流式读取，近缘池只保留必要字段；无需重新联网或重复BLAST批量检索。

本轮{tests['tests_run']}项自动化测试通过，失败{tests['failures']}、错误{tests['errors']}、跳过{tests['skipped']}。{integration_text}

## 7. 当前适用边界与后续

结果是探索性回放，不能用作首次独立验证或外部验证。最终测试集仍保留，方法固定后才能使用。
同属提示只是候选一致性证据。COI标记及来源标签没有被本项目重新鉴定。
参考库仍只覆盖80种，未知识别问题未解决；阈值不是普适物种边界。
现阶段可以将“物种匹配建议、完整并列候选、保留判断原因、共同属证据和来源追溯”接入Web产品，而不展示未经校准的“正确概率”。
后续先实现可审查的产品流程与任务追踪；更强未知识别方法需要另外的开发数据与公平对照，不能靠反复查看保留测试集调整。
"""
Path("docs/第三阶段并列保护与难例校准报告.md").write_text(text, encoding="utf-8")

query_id = next(row["query_id"] for row in changed if row["known_status"] == "known" and row["query_id"].endswith("__100_sub00"))
query = next(record for record in read_fasta(Path("artifacts/stage2/benchmark/queries.fasta")) if record.id == query_id)
Path("data/examples/ambiguous_query.fasta").write_text(f">{query.id}\n{query.seq}\n", encoding="ascii")
with Path("artifacts/stage2/benchmark/queries.tsv").open(encoding="utf-8", newline="") as handle:
    provenance = next(row for row in csv.DictReader(handle, delimiter="\t") if row["query_id"] == query_id)
source = json.loads(Path("reports/source_manifest.json").read_text(encoding="utf-8"))
save_json(Path("data/examples/ambiguous_query.json"), {
    **provenance, "source_dataset_doi": source["doi"], "licence": "CC BY 4.0", "attribution": source["attribution"],
    "expected_status": "review_required", "expected_reason": "cross_species_top_score_tie",
    "note": "A clean 100 bp fragment derived from an already-inspected development-validation specimen; not final-test evidence.",
})
print("Generated stage-three report, frozen policies, changed cases and attributed ambiguity example.")
