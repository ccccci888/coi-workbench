"""Report the frozen external snapshot, complete controls, provenance and failures."""
from collections import Counter, defaultdict
from pathlib import Path
import json
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import external_validation as study
from fishbarcode.data import save_json, write_tsv

root = study.ROOT
read = study.read
summary = read(root / "summary.json")
panel = read(root / "panel_manifest.json")
audit = read(root / "audit.json")
retrieval = read(root / "retrieval_manifest.json")
selected = read(root / "accepted_sources.json")
assert not audit["failed"]
sources = study.coverage.evidence.tsv(root / "native_queries.tsv")
cases = {row["query_id"]: row for row in read(root / "ref4/features.json")}
raw_decisions = study.coverage.evidence.tsv(root / "native_decisions.tsv")
by_method = defaultdict(dict)
for row in raw_decisions:
    row["assigned_species"] = row["assigned_species"] or None
    by_method[row["method"]][row["query_id"]] = row
labels = {"lr_base": "逻辑回归：基础", "lr_evidence": "逻辑回归：证据", "rf_base": "随机森林：基础", "rf_evidence": "随机森林：证据", "rule_tuned": "固定规则"}
table = []
for family in ["rule_tuned", "lr_base", "lr_evidence", "rf_base", "rf_evidence"]:
    for size in [2, 4]:
        score = summary["native"][f"ref{size}_{family}"]
        table.append(f"| {labels[family]} | {size} | {score['known_correct_assignments']}/55 | {score['known_wrong_assignments']} | {55-score['known_assigned_queries']} | "
                     f"{score['unknown_false_assignments']}/18 | {score['known_correct_assignment_rate_macro_species']:.2%} | {score['unknown_false_assignment_rate_macro_species']:.2%} | {score['balanced_utility']:.4f} |")
write_tsv(root / "comparison_table.tsv", [{"method": name, **{key: value for key, value in score.items() if not isinstance(value, dict)}} for name, score in summary["native"].items()])
write_tsv(Path("reports/external_validation_sources.tsv"), sources)
failures = []
for identifier, row in by_method["ref4_rf_base"].items():
    bad_known = row["known_status"] == "known" and row["assigned_species"] != row["species"]
    bad_unknown = row["known_status"] == "unknown" and row["assigned_species"] is not None
    if not bad_known and not bad_unknown:
        continue
    case = cases[identifier]
    candidates = case["prediction"]["candidates"]
    failures.append({"accession": identifier, "label": row["species"], "known_status": row["known_status"],
                     "assigned_species": row["assigned_species"], "status": row["status"], "country": row["country"], "study_key": row["study_key"],
                     "top_candidate": case["top_species"], "top_identity_percent": 100*case["features"]["top_identity"],
                     "top_coverage_fraction": case["features"]["top_coverage"], "species_margin": case["features"]["species_margin"],
                     "top_score_tied_species": case["prediction"]["top_score_tied_species"], "candidates": candidates[:3],
                     "source_url": case["source_url"]})
save_json(root / "failure_cases.json", failures)
signatures = {tuple((identifier, row["assigned_species"]) for identifier, row in sorted(by_method[name].items())) for name in read(study.coverage.ROOT / "training_manifest.json")["models"]}
study_frequency = Counter(row["study_key"] for row in sources)
summary_notes = {"all_eight_learned_models_native_decisions_identical": len(signatures) == 1,
                 "native_query_length_range": [min(int(row["query_length"]) for row in sources), max(int(row["query_length"]) for row in sources)],
                 "primary_study_key_count": len(study_frequency), "all_linked_publication_keys": panel["studies"],
                 "most_represented_primary_studies": dict(study_frequency.most_common(5)),
                 "no_outcome_based_retrieval_expansion": True, "synthetic_query_experiments": "Not performed in this external round; native sequences only."}
save_json(root / "analysis_notes.json", summary_notes)

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "svg.fonttype": "none"})
methods = ["ref2_rule_tuned", "ref4_rule_tuned", "ref2_rf_base", "ref4_rf_base"]
names = ["Rule: 2 refs", "Rule: 4 refs", "RF: 2 refs", "RF: 4 refs"]
fig, axes = plt.subplots(1, 2, figsize=(12, 4.6), layout="constrained")
for ax, known in [(axes[0], True), (axes[1], False)]:
    left = [0] * len(methods)
    segments = [("Correct", "#0f766e"), ("Wrong", "#dc2626"), ("Review", "#cbd5e1")] if known else [("Rejected / review", "#0f766e"), ("False assignment", "#dc2626")]
    for label, color in segments:
        values = []
        for method in methods:
            score = summary["native"][method]
            if known:
                count = score["known_correct_assignments"] if label == "Correct" else score["known_wrong_assignments"] if label == "Wrong" else score["known_queries"] - score["known_assigned_queries"]
            else:
                count = score["unknown_queries"] - score["unknown_false_assignments"] if label == "Rejected / review" else score["unknown_false_assignments"]
            values.append(count)
        bars = ax.barh(names, values, left=left, color=color, label=label)
        ax.bar_label(bars, labels=[str(v) if v else "" for v in values], label_type="center", color="white" if color != "#cbd5e1" else "#0f172a")
        left = [a+b for a,b in zip(left, values)]
    ax.invert_yaxis()
    ax.set_title("55 known records / 27 species" if known else "18 unknown records / 12 species", fontsize=11)
    ax.set_xlabel("Native GenBank records (counts, not species macro-rates)")
    ax.legend(loc="lower left", bbox_to_anchor=(0, -.42), ncol=3 if known else 2, fontsize=9)
fig.suptitle("Frozen cross-source validation: 73 provenance-filtered native sequences\n32 genera; original models and thresholds unchanged", fontsize=13)
for extension in ["png", "svg"]:
    fig.savefig(root / f"native_outcomes.{extension}", dpi=180, bbox_inches="tight")
plt.close(fig)

primary = summary["comparisons"]["primary_rf4_vs_rule4"]
secondary = summary["comparisons"]["secondary_rf4_vs_rf2"]
reasons_table = "\n".join(f"| {key} | {value} |" for key, value in sorted(panel["exclusion_reason_counts"].items()))
error_table = "\n".join(f"| [{row['accession']}]({row['source_url']}) | {row['label']} | {row['assigned_species'] or '复核'} | {row['top_identity_percent']:.3f}% | "
                        f"{100*row['top_coverage_fraction']:.2f}% |" for row in failures if row["assigned_species"] is not None)
report = f"""# 跨来源验证：冻结模型在公开GenBank鱼类COI序列上的表现

## 核心结果

本轮没有重新训练模型或调阈值。按预先方案从96个目标物种下载1925条GenBank记录，经来源、标签、标记和重复排查后保留73条天然COI序列：
55条来自27个已知参考物种，18条来自12个库外未知物种，共32个属，关联{panel['studies']}个发表文献标识、{len(panel['countries'])}个来源国家/地区标签。
这些是经保守排查的跨来源便利样本，不是随机代表性采样，也不能完全排除不可见的来源关联。

预先指定主模型（4组参考基础随机森林）正确分配已知45/55条、已知错分1条、复核9条，未知误接收2/18条。
同参考库的固定规则正确分配已知46/55条、已知错分1条、复核8条，未知同样误接收2/18条。
主要比较的物种宏平均平衡效用差为{100*primary['balanced_utility_difference']:.3f}个百分点，属簇百分位95%区间
[{100*primary['percentile_interval_95'][0]:.3f}, {100*primary['percentile_interval_95'][1]:.3f}]个百分点。
本轮未观察到学习模型优于固定规则，内部开发面板的参考数量收益也未在这批外部天然序列上复现。

## 为什么这比从同一集合继续抽样更进一步

来源改为NCBI GenBank公开记录，并保留登录号/版本、原作者物种名、来源地点、标本标识、发表文献和原始GenBank文件。
GenBank官方说明其不对数据使用和分发加限制，同时提醒提交者可能存在第三方权利；不能自动将所有GenBank记录称作CC BY数据。
参见 [GenBank Data Usage](https://www.ncbi.nlm.nih.gov/genbank/about/)。

实际保留的来源例如：

- [DNA barcodes of the native ray-finned fishes in Taiwan](https://doi.org/10.1111/1755-0998.12601)，对应如KU885606.1、KU942724.1等记录。
- [DNA barcoding of marine teleost fishes in Cebu, the Philippines](https://doi.org/10.1038/s41598-023-41832-9)，对应如OR113824.1。
- 其他记录链接各自的发表文献，完整73条登录号、来源和引文见 `reports/external_validation_sources.tsv`。

这是不同来源的公开记录检验，已知物种可能在模型原校准类别中出现；不是所有物种/属都对模型完全未知。
未知的定义是目标物种不在本项目的66种参考库中，不表示发现新物种。所有标签仍沿用原提交者，未重新鉴定标本。

## 预先方案与严格筛选

协议种子2026120902，下载和评价前保存，协议输入绑定见retrieval_manifest.json；物种名单为固定参考66种和上一轮预选未知30种。
每物种按官方检索快照保留前80条结果，未为改善预测而扩大检索。缓存官方URL、时间、原始字节SHA-256和GenBank元数据。
起初采用串行请求，之后保留快照并以4个连接、全局每次至少0.55秒间隔续传，未改变名单或筛选规则。

保留条件：

1. 原记录物种名与目标二名法精确一致；不将异名自动映射为模型标签。
2. COI/CO1/COX1注释的CDS或gene片段500～800 nt、覆盖记录至少90%，按注释方向提取，模糊碱基不超过1%。优先CDS。
3. 具有非澳大利亚的来源地点标签，并链接已发表参考文献；只含Direct Submission或Unpublished的记录不保留。
4. 排除原CSIRO全部标本表中的登录号、强标本/样本标识，排除CSIRO/ANFC等来源元数据和相关原集合作者姓氏线索。
5. 排除与原CSIRO原始序列完全相同或两向完全包含的序列，并合并外部重复序列/标本组，隔离跨物种完全重复冲突。
6. 按固定哈希选择，每物种至多3个独立观察序列/标本组、每物种每发表研究至多1条；筛选阶段不看模型结果。

这是一种较严格的“新观察序列变体”检验：自然界不同标本也可能共享完全相同的单倍型，它们会因序列排重而被移除，因此已知查询可能更难，不能当作常规使用总体的无偏准确率。
原筛选种子索引覆盖长度至少500 nt的原始条目，审计另对全部9767条原始序列（包含47条更短原序列）做两向穷举包含检查；73条保留序列均无重叠，未修改评价队列或结果。

1925条候选最终保留73条；96个目标中有57个没有合格记录。源国家/地区标签包括：{', '.join(panel['countries'])}。
标签包含海域和地区，不应直接称为24个独立国家。发表标识可能跨多个属，记录元数据也可能有缺漏，保守排查不能证明所有生物样本完全独立。

| 排除或未选入原因 | 条目数 |
|---|---:|
{reasons_table}

一条记录可有多个原因，以上计数不能相加当作总排除数。“同研究/物种上限”是合格记录的预先抽样限制，不表示数据错误。
不完整标记检索、前80条上限、发表和来源要求、强排重及便利物种名单均产生选择偏差。

## 冻结评价流程

使用上一轮8个模型及各自的2组/4组参考、已保存分数阈值和4套规则，不重新估计标准化、模型权重或阈值。
接受队列、来源审计和输入/模型哈希先保存，再对73条天然片段分别使用两个真实参考库检索。
特征提取复用已验证的6项基础及10项多参考证据函数；所有输入不含真实查询类别，特征文件无监督目标列。
所有方法继续共享无命中及跨物种最高分同分时要求复核的保护。
本轮只评价原生序列，没有新增模拟替换、短片段或重复调参，以免把人工衍生数量误作外部独立标本数。

## 完整对照

正确分配、错误分配和复核分别统计；复核已知不计正确，未知误接收计错。
不同物种保留1～3条记录，所以按条数比例与物种宏平均不同，必须区分。

| 方法 | 每种参考组 | 已知正确 | 已知错分 | 已知复核 | 未知误接收 | 已知正确率（物种宏） | 未知误接收率（物种宏） | 平衡效用 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
{chr(10).join(table)}

原95%/80%规则与对应已保存调优规则输出相同，完整12臂保留在summary.json和native_decisions.tsv。
8个学习模型在这73条上的逐条分配决定{('完全相同' if summary_notes['all_eight_learned_models_native_decisions_identical'] else '并非完全相同')}；即使这次决定相同，也不能推出这些模型在总体任务上等价。

![外部天然序列的计数结果](native_outcomes.png)

以4参考基础随机森林为例：按条数已知正确率45/55＝81.82%，按物种宏平均为83.95%；未知按条数2/18＝11.11%，按物种宏平均为16.67%。
固定规则对应按条数已知正确率46/55＝83.64%，物种宏平均87.65%。这些是不同分母下的指标，不能混用。

主要比较是4参考基础随机森林相对4参考固定规则，效用差{100*primary['balanced_utility_difference']:.3f}个百分点，
95%区间[{100*primary['percentile_interval_95'][0]:.3f}, {100*primary['percentile_interval_95'][1]:.3f}]。
次要比较是基础随机森林4参考相对2参考，差为0，区间[0,0]；原因是该样本上二者决定完全相同，**不是总体无差异的证明**。
1000次配对属簇bootstrap在已知属、未知属和混合属分层；每次保持同属各物种和记录共同重采样，并重新按物种宏平均计算。
32个属之间仍可能共享发表研究，属簇区间不能覆盖全部研究层级依赖、标签与选择偏差，尤其未知只有12种，结论需克制。

## 必须保留的错误案例

4参考基础随机森林的错误分配如下，已知复核另见failure_cases.json：

| 登录号 | 原作者物种标签 | 预测物种 | 最高一致率 | 查询覆盖 |
|---|---|---|---:|---:|
{error_table}

FJ165392.1按来源标为Synaphobranchus affinis，却更接近参考中的S. brevidorsalis：99.383%一致率、100%覆盖；
来源标签对应的S. affinis候选一致率为95.988%。本实验按原标签将其计为错分，不能自行改标签或删除不利案例。
仅能确认参考匹配证据与来源标签冲突，不能据此断定哪一侧的物种鉴定正确。
两个未知误接收均为同属候选，说明高一致率和候选差距仍无法排除缺失的近缘物种。

固定规则比学习模型多正确保留KU942786.1这一已知序列；其S. brevidorsalis最高命中一致率95.082%，覆盖99.28%，
学习模型要求复核，固定95%/80%规则接受。此处如实保留阈值取舍，没有为修复这一条而重新调整模型。

## 对项目主线的影响

跨来源小样本没有支持“复杂模型稳定优于固定规则”，也没有重现上一轮2组到4组的收益。
论文应区分内部开发上的局部正向结果、参考规模敏感性和本轮外部负结果，不能只保留最好的一轮。
更可辩护的工程贡献是：可追溯参考数据、按属/标本隔离的评价、未知与歧义保留、参考证据展示，以及来源迁移下的失败分析。
这些软件与实验贡献不能直接替代算法新颖性证明；现阶段仍不应声称可靠识别所有未知物种或显著领先现有方法。

下一步适合整合研究结论、明确系统输出边界，并将论文与工程设计围绕已证实行为组织起来。原最终测试在方法固定前继续保留。
当前未开发产品界面，也没有发送邮件或公开发布仓库。

## 审计与复现

既有33项单元测试通过，本轮{audit['passed']}项审计通过，8个原模型哈希和阈值均未变，重载可复现全部外部接受分数和决定。
审核包括来源/标记负例、反向和长短包含、全部9767原序列穷举排重、原始GenBank注释重建、物种/研究上限、原始官方URL与侧车哈希、逐条指标和bootstrap复现。
原最终测试划分文件没有被打开或预测；原始CSIRO全源序列仅用于重复排查，旧内部实验结果保持原哈希。

主要文件：

- `experiments/external_validation_protocol.json`：预先方案。
- `data/raw/external_ncbi/`：官方搜索、GenBank原始快照和URL/时间/SHA-256侧车。
- `artifacts/external_validation/retrieval_manifest.json`：96物种目标名单及全部模型/参考输入绑定。
- `panel_manifest.json`、`eligibility.tsv`、`candidates.json`、`accepted_sources.json`：筛选审计与冻结队列。
- `native_queries.fasta/tsv`：73条原生查询与来源字段。
- `ref2/`、`ref4/`：各自完整命中与特征。
- `summary.json`、`native_decisions.tsv`、`per_species.tsv`、`failure_cases.json`、`audit.json`：完整结果、错误和检查。
- `reports/external_validation_sources.tsv`：便于审阅的公开登录号、来源和引文索引。
- `curation_snapshot.py`、`evaluation_snapshot.py`：实际执行快照；评价代码SHA-256 `{summary['evaluation_runner_sha256']}`。

依赖沿用requirements-experiments.lock.txt，需已有上一轮冻结参考和模型。从没有本轮完成结果的工作区运行：

```powershell
.\\.venv\\Scripts\\python.exe experiments/external_validation.py prepare
.\\.venv\\Scripts\\python.exe experiments/external_validation.py download
.\\.venv\\Scripts\\python.exe experiments/external_validation.py curate
.\\.venv\\Scripts\\python.exe experiments/external_validation.py search
.\\.venv\\Scripts\\python.exe experiments/external_validation.py evaluate
.\\.venv\\Scripts\\python.exe experiments/validate_external_validation.py
.\\.venv\\Scripts\\python.exe experiments/summarize_external_validation.py
```

完成评价不会被覆盖。缓存使重跑检索使用固定访问记录，新的实时检索不能保证与本次搜索快照相同。
BLAST使用普通本机临时路径，以避开本环境沙箱特殊路径的NCBI库问题。所有joblib均来自项目原先本机训练，不加载下载的模型文件。
"""
(root / "results.md").write_text(report, encoding="utf-8")
figure_dir = Path("docs/figures")
figure_dir.mkdir(exist_ok=True)
for extension in ["png", "svg"]:
    shutil.copyfile(root / f"native_outcomes.{extension}", figure_dir / f"external_validation_native_outcomes.{extension}")
Path("docs/external_validation_report.md").write_text(report.replace("](native_outcomes.png)", "](figures/external_validation_native_outcomes.png)"), encoding="utf-8")
save_json(Path("reports/external_validation_summary.json"), {**summary, "cohort": panel, "audit": audit, "analysis_notes": summary_notes, "protocol": retrieval["protocol"]})
print(json.dumps({"report": "docs/external_validation_report.md", "learned_models_identical_decisions": summary_notes['all_eight_learned_models_native_decisions_identical'],
                  "source_index": "reports/external_validation_sources.tsv", "primary_rf4": {key: summary["native"]["ref4_rf_base"][key] for key in ["known_correct_assignments", "known_wrong_assignments", "unknown_false_assignments"]}}, indent=2))
