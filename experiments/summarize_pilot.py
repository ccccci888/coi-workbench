"""Summarize the first supervised experiment; no model fitting or product code changes."""
import csv
from importlib.metadata import version
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from fishbarcode.data import save_json, write_tsv
from fishbarcode.experiment import evaluate, metrics, paired_species_bootstrap
from fishbarcode.policy import guarded_decision

root = Path("artifacts/learned_pilot")
summary = json.loads((root / "summary.json").read_text(encoding="utf-8"))
cases = json.loads((root / "features.json").read_text(encoding="utf-8"))
replay = [row for row in cases if row["fold"] == "validation"]
package = json.loads(Path("reports/stage3_policies.json").read_text(encoding="utf-8"))
_, rule_rows = evaluate(replay, package["policies"]["tie_guard"])
with (root / "replay_decisions.tsv").open(encoding="utf-8", newline="") as handle:
    all_decisions = list(csv.DictReader(handle, delimiter="\t"))
for row in all_decisions:
    row["assigned_species"] = row["assigned_species"] or None
    row["query_length"] = int(row["query_length"])
comparisons = {}
for name in summary["models"]:
    selected = [row for row in all_decisions if row["model"] == name]
    comparisons[name] = paired_species_bootstrap(selected, rule_rows, seed=summary["protocol"]["seed"], replicates=1000)
save_json(root / "exploratory_species_comparisons.json", comparisons)
labels = {"rule": "固定阈值＋并列保护", "lr_base": "逻辑回归：普通特征", "lr_local": "逻辑回归：加入局部特征",
          "lr_local_hard": "逻辑回归：局部特征＋难例", "rf_base_hard": "随机森林：普通特征＋难例", "rf_local_hard": "随机森林：局部特征＋难例"}
records = [{"method": "rule", **summary["rule_baseline"]}]
records += [{"method": name, **row["replay"]} for name, row in summary["models"].items()]
table = "\n".join(f"| {labels[row['method']]} | {row['known_correct_assignments']}/400 | {row['known_correct_assignment_rate_macro_species']:.2%} | "
                  f"{row['unknown_false_assignments']}/200 | {row['unknown_false_assignment_rate_macro_species']:.2%} | {row['balanced_utility']:.4f} |" for row in records)
write_tsv(root / "comparison_table.tsv", [{key: value for key, value in row.items() if not isinstance(value, dict)} for row in records])

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "svg.fonttype": "none"})
names = ["Rule", "LR base", "LR + local", "LR local + hard", "RF base + hard", "RF local + hard"]
fig, axes = plt.subplots(1, 2, figsize=(13, 5), layout="constrained")
for ax, key, title in [(axes[0], "known_correct_assignment_rate_macro_species", "Known correct assignment: higher is better"),
                       (axes[1], "unknown_false_assignment_rate_macro_species", "Unknown false assignment: lower is better")]:
    values = [100 * row[key] for row in records]
    bars = ax.bar(names, values, color=["#64748b", "#60a5fa", "#3b82f6", "#2563eb", "#34d399", "#059669"])
    ax.bar_label(bars, labels=[f"{value:.2f}%" for value in values], padding=4)
    ax.set_ylim(0, 110)
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.set_ylabel("Macro-average across species (%)")
    ax.set_title(title, fontsize=11)
    ax.tick_params(axis="x", rotation=25)
    ax.yaxis.grid(alpha=0.2)
    ax.set_axisbelow(True)
fig.suptitle("Supervised pilot: previously inspected 600-query replay\n40 known + 4 unknown species; final test unused", fontsize=13)
for extension in ["png", "svg"]:
    fig.savefig(root / f"comparison.{extension}", dpi=180)
plt.close(fig)

audit = json.loads((root / "validation.json").read_text(encoding="utf-8"))
best = summary["models"]["rf_local_hard"]["replay"]
interval = comparisons["rf_local_hard"]["descriptive_percentile_interval_95"]
text = f"""# 可学习判断模型：第一轮实验

## 结论

本轮实际训练了逻辑回归和随机森林，共5个最终模型、15个按物种分组的交叉验证模型。模型文件、系数或树重要性、折分清单、OOF分数、阈值和逐条输出均已保存。
这是对BLAST检索候选的监督学习验真：学习是否接受最高候选，不是直接从DNA预测物种的神经网络。
局部特征加难例的随机森林相对规则基线保持已知正确数393/400，未知错误由38降为35；局部特征在逻辑回归上反而更差。没有证据支持“新增特征普遍有效”或“创新已经成功”。

## 数据和公平对照

- 只使用现有开发数据：原校准720条，加入100条物种移除模拟后最多820条；原已查看验证查询600条，最终测试集未使用。
- 拟合目标：最高候选正确且唯一时为1，其他为0。所有方法共享无命中和跨物种同分保留判断规则，避免把规则收益算作学习收益。
- 普通特征6项：查询长度、一致率、覆盖度、每碱基bit score、不同物种分数差距、是否有第二候选。
- 局部特征6项：两个候选参考序列在查询坐标重叠区的分歧和覆盖、可比性、近分候选比例、前五物种的分数熵及同属比例。
- 特征函数没有接收真实物种标签，参考重叠通过HSP坐标映射计算，包含反向方向和空位处理。
- 所有衍生片段、同物种及物种移除模拟留在同一交叉验证折；3折OOF，标准化和拟合仅使用各训练折。
- 所有模型都在同一720条原始校准查询的OOF分数上选择接受阈值，要求已知正确率至少95%。模拟难例不参与操作阈值选择，便于隔离训练数据的影响。
- 固定模型参数与权重方案在训练前写入协议，没有根据600条回放结果调模型。
- 逻辑回归C=1、max_iter=2000；随机森林200棵树、最大深度6、最小叶子5。训练在CPU上完成。

## 旧开发查询探索性回放

| 方法 | 已知正确 | 已知正确率 | 未知错误 | 未知错误率（物种宏平均） | 平衡效用 |
|---|---:|---:|---:|---:|---:|
{table}

![实验对比](comparison.png)

未知误分的按查询比例与物种宏平均不同：随机森林局部＋难例为35/200={best['unknown_false_assignment_rate_micro']:.2%}，物种宏平均为{best['unknown_false_assignment_rate_macro_species']:.2%}。
相对规则基线，宏平均下降1.75个百分点，已知正确数相同，但接受/拒绝的具体已知查询有所变化，不能说每个已知样本都保持不变。
探索性配对物种bootstrap的平衡效用差区间为[{interval[0]:.4f}, {interval[1]:.4f}]。只有4个未知物种，且比较了多个模型，此区间不支持外部泛化承诺。
OOF操作点全部达到100%已知正确、0%原真实未知误分，回放明显变差，再次提示现有校准物种覆盖不足。

## 训练和数值核查

所有5个模型已保存并重载，对同一回放特征的分数一致；逻辑回归有实际拟合的非零系数，随机森林各有200棵已拟合的树。
审计检查全部通过，见 `validation.json`；既有项目输入哈希未变。
训练中StandardScaler对恒定特征的加权方差出现约1e-42的负舍入残差并发出sqrt警告。已核查：这些列确为常量，缩放系数按常量处理为1，所有模型输出、尺度及OOF分数均有限，保存重载一致。没有隐藏警告、改写原始结果或据此调整模型。

## 如何理解创新性

已完成真正的监督模型训练和首轮消融，结果支持继续考察局部参考证据，但收益很小且模型依赖明显。
普通随机森林本身也有改善；局部特征的增量主要表现为同样未知错误数下多保留2条正确已知查询，不能把整个提升都算作局部特征贡献。
下一步应扩大未用过的开发物种/难例，预先固定评价方案，再判断这一设计是否有稳定收益；最终测试集应继续保留到方法固定后。暂不开发产品，不据此撰写“创新成功”的论文结论。

## 文件与复现

- `experiments/learned_pilot_protocol.json`：训练前固定协议。
- `experiments/learned_pilot.py`：隔离实验代码，既有产品/CLI代码未修改。
- `runner_snapshot.py`：本轮实际运行代码快照。
- `feature_manifest.json`、`features.json`：来源哈希及特征。
- `species_folds.json`、`cross_validation_audit.json`：按物种分组与拟合记录。
- `models/*.joblib`：5个本地实验模型；只加载本项目生成的可信模型文件。
- `*_oof.tsv`、`*_threshold_grid.tsv`、`replay_decisions.tsv`：OOF、阈值和完整预测。
- `environment.txt`：本轮依赖版本。

本目录的结果按本轮快照保存，不覆盖前三阶段报告。当前模型分数未经独立概率校准，不能作为生物鉴定正确概率。
"""
(root / "results.md").write_text(text, encoding="utf-8")
packages = ["scikit-learn", "scipy", "joblib", "numpy", "narwhals", "threadpoolctl", "cloudpickle", "matplotlib"]
(root / "environment.txt").write_text("\n".join(f"{name}=={version(name)}" for name in packages) + "\n", encoding="utf-8")
print("Generated exploratory pilot report, comparisons, figure and dependency versions.")
