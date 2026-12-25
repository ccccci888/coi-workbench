"""Build the milestone report from actual local audit, split and baseline results."""
import json
from pathlib import Path
import platform
from urllib.parse import urlsplit, urlunsplit

from fishbarcode.data import load_barcodes, save_json


def read(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


audit = read("data/processed/audit.json")
split = read("data/splits/split_manifest.json")
baseline = read("artifacts/baseline_dev/summary.json")
metadata = read("data/raw/csiro_v3_metadata.json")
sources = []
for name in ["DS-AUSDDP_COIsequences_Process_SampleID.fas", "DS-AUSDDP_specimen_sheets.xlsx"]:
    source = read(f"data/raw/{name}.source.json")
    source["resolved_url"] = urlunsplit((*urlsplit(source["resolved_url"])[:3], "", ""))
    sources.append({"filename": name, **source})
manifest = {
    "dataset": metadata["title"], "collection_api_id": 64190, "version": metadata["versionNumber"],
    "doi": metadata["doi"], "licence": metadata["licence"],
    "licence_url": "https://creativecommons.org/licenses/by/4.0/",
    "source_metadata_url": "https://data.csiro.au/dap/ws/v2/collections/64190",
    "attribution": metadata["attributionStatement"], "files": sources,
}
save_json(Path("reports/source_manifest.json"), manifest)
save_json(Path("reports/data_audit.json"), audit)
save_json(Path("reports/split_summary.json"), split)
save_json(Path("reports/baseline_dev_summary.json"), baseline)
known, unknown = [baseline["partitions"][key] for key in ["dev_known", "dev_unknown"]]
verification = read("reports/test_results.json") if Path("reports/test_results.json").exists() else None
integration = read("reports/blast_integration_check.json") if Path("reports/blast_integration_check.json").exists() else None
verification_text = (f"实际执行 {verification['tests_run']} 项自动化测试，失败 {verification['failures']}、错误 {verification['errors']}、跳过 {verification['skipped']}。"
                     if verification else "自动化测试结果摘要尚未生成。")
integration_text = (f"真实BLAST端到端检查通过 {sum(integration['checks'].values())}/{len(integration['checks'])} 项。"
                    if integration else "真实BLAST端到端检查结果摘要尚未生成。")
partition_lines = "\n".join(f"| {name} | {stats['records']} | {stats['species']} | {stats['genera']} |"
                            for name, stats in split["partitions"].items())
exclusion_lines = "\n".join(f"| {name} | {count} |" for name, count in audit["exclusion_reason_counts"].items())

text = f"""# 第一阶段：数据可行性与识别基线报告

本报告由 `scripts/write_stage1_report.py` 根据实际运行结果生成。
状态：第一阶段完成；Web界面、阈值决策与改进策略尚未实现，最终测试集尚未评估。

## 1. 数据来源与许可

- 数据集：{metadata['title']}，CSIRO第{metadata['versionNumber']}版。
- DOI：https://doi.org/{metadata['doi']}
- 元数据：https://data.csiro.au/dap/ws/v2/collections/64190
- 许可：{metadata['licence']}（CC BY 4.0）。这是数据许可，论文正文的许可另行处理。
- 文献：https://doi.org/10.1038/s41597-025-04375-4
- 署名：{metadata['attributionStatement']}
- 来源文件SHA-256、大小与获取时间见 `reports/source_manifest.json`。
- 源数据文件于2024年上传；本项目固定使用CSIRO第3版的许可和数据记录，未将实时BOLD查询结果混入该快照。

原始FASTA与Excel各有 {audit['source_fasta_records']} 条记录，标本编号和标签均可一一对应。
原始文件保存在 `data/raw/`，清洗结果另存，未修改原始数据。

## 2. 清洗规则与实际数量

1. 按FASTA中的Process ID关联Excel `Lab Sheet` 的标本记录，核对Sample ID和Identification。
2. 去掉FASTA中的对齐横线，保留原始长度、横线数量与原始文件。
3. 保留去横线后长度500—800 bp、模糊碱基比例不超过1%的序列。
4. 仅将符合严格双名形式的标签用于当前物种级评估；sp.、cf.等未定或附限定标签排除。
5. 完全相同或互为反向互补的序列归为同一组；跨物种标签冲突整组隔离。

| 指标 | 实际数量 |
|---|---:|
| 原始序列/标本 | {audit['source_fasta_records']} |
| 移除了对齐横线的原始记录 | {audit['transformations']['records_with_alignment_gaps_removed']} |
| 通过格式与质量筛选，尚未排除标签冲突 | {audit['pre_conflict_accepted']} |
| 跨物种精确序列冲突组 | {audit['cross_species_conflicting_sequence_groups']} |
| 最终接受记录 | {audit['accepted_records']} |
| 排除记录 | {audit['excluded_records']} |
| 接受记录中的物种 | {audit['accepted_species']} |
| 由双名首词得到的属 | {audit['accepted_genera']} |
| 精确序列/反向互补组 | {audit['unique_sequence_groups']} |
| 至少3个精确序列组的物种 | {audit['species_with_at_least_3_unique_groups']} |

| 排除原因 | 涉及记录数 |
|---|---:|
{exclusion_lines}

原因可以重叠，不能将原因计数简单相加作为排除总量。跨物种相同序列并不能证明标签错误，也可能反映条形码分辨力限制等问题；当前先隔离，保留 `data/processed/conflicts.tsv` 供后续分析。

未独立验证物种鉴定、污染、COI标记真实性、翻译框或终止密码子。Excel中的相关标记为空不等于本项目验证通过。数据仍以作者标注为准。

## 3. 第一版开发子集与防重叠规则

- 固定种子：{split['seed']}；选择100个符合条件的物种。
- 80个已知物种，每种保留一个开发查询组和一个最终测试查询组，其余选中组进入参考库。
- 开发、测试各留出10个不同的未知物种；各有5种的属出现在参考库中，另5种的属不在参考库中。
- 开发和测试的“库外属”互不重叠。
- 按标本ID与精确序列组进行连通分组，每组保留一个代表；每物种最多选8组。
- 序列ID、标本ID、精确序列及其反向互补组均检查跨集合无重叠。

| 集合 | 序列 | 物种 | 属 |
|---|---:|---:|---:|
{partition_lines}

开发集未知查询中，有 {split['unknown_queries_with_genus_in_reference']['dev_unknown']} 条在参考库中存在同属物种；最终测试对应 {split['unknown_queries_with_genus_in_reference']['test_unknown']} 条。

这是便于开发的便利子集：要求物种有多个独立组，会产生选择偏差；参考库只覆盖80种，不代表全部海洋鱼类。
精确去重不等于相似性独立：同种的近似但非完全相同序列可以跨集合，这符合当前同种检索任务，但不能宣称跨同源性泛化。
冲突组被隔离也会降低任务歧义，后续应单独分析这些困难样本。

## 4. 已跑通的本地检索基线

工具为NCBI BLAST+ 2.17.0，官方压缩包MD5校验通过。Python版本为 {platform.python_version()}。
命令完整记录在每次运行的 `run.json` 中。主要设置：blastn、word_size=7、双链检索、dust=no、soft_masking=false、E-value≤1e-5、每对查询/参考保留一个最佳HSP。
检索请求的目标数量等于参考记录数；将命中按物种聚合，展示每个物种的最佳命中，避免重复记录充当投票。
相似度是比对一致率，查询覆盖度是HSP查询区间长度/查询全长；二者都不是正确概率。
当前直接选最高bit score；同分候选保留并列信息，以固定次序产生基线预测。没有实现校准、未知拒识或属级回退。

| 开发集指标 | 实际结果 |
|---|---:|
| 已知查询 | {known['queries']} |
| 已知物种Top-1正确 | {known['correct_species']} / {known['queries']} |
| 已知物种Top-1准确率 | {known['top1_species_accuracy']:.2%} |
| 已知查询检索耗时 | {known['elapsed_search_seconds']:.3f} s |
| 未知查询 | {unknown['queries']} |
| 未知物种被分配库内物种 | {unknown['matched_queries']} / {unknown['queries']} |
| 未知查询错误物种分配率 | {unknown['false_species_assignment_rate']:.2%} |
| 未知查询最高分跨物种并列 | {unknown['top_score_species_ties']} |
| 未知查询检索耗时 | {unknown['elapsed_search_seconds']:.3f} s |

耗时仅为本机一次检索过程，不包含数据准备、临时文件复制和建库，不作为正式性能基准。
已知物种100%仅针对这80条开发查询。未知物种100%被分配是强制Top-1基线的局限，不能据此声称拟议策略有创新收益。
下一阶段必须加入固定相似度/覆盖度阈值对照，并在同属近缘未知物种、短片段等条件下比较。
最终测试集没有运行；开发结果不替代最终测试或外部数据验证。

## 5. 工程验证与当前限制

- 数据下载保留来源、时间、文件大小、SHA-256；重复下载前检查已有源文件，拒绝悄悄接受变动。
- 建库保存参考序列和元数据SHA-256；识别前校验，阻止使用与参考库不一致的数据库。
- Windows中文目录及受限虚拟临时目录下遇到NCBI建库失败；实现隔离临时目录中转，在普通本地环境运行验证通过。临时目录用完即清理。
- 自动化测试覆盖反向互补分组、跨标本/序列传递分组、标签不一致、跨物种同序列隔离、实际划分复现与泄漏检查、不同物种候选聚合和反向链覆盖度。
- {verification_text}{integration_text}见 `reports/test_results.json` 和 `reports/blast_integration_check.json`。端到端检查仅验证一个开发样本、其衍生片段与随机阴性对照的工程行为，不是短片段识别效果评估。
- 仍未完成Web界面、短片段/含错模拟评估、阈值校准、属级回退、外部验证和正式性能评测。

## 6. 下一阶段

1. 固定本阶段数据划分与基线配置。
2. 在开发集合内生成短片段和受控错误样本，所有衍生片段继承原始样本划分。
3. 加入固定阈值对照，探索长度、候选物种分数差距与分类一致性的组合规则。
4. 同时报告正确率、可判断比例和未知错误确定率，验证取舍。
5. 策略与参数固定后，才执行保留的最终测试集。
"""
Path("docs").mkdir(exist_ok=True)
Path("docs/第一阶段数据验证报告.md").write_text(text, encoding="utf-8")

# A real development query is shipped as a small, attributed runnable example.
example = load_barcodes(Path("data/splits/dev_known"))[0]
Path("data/examples").mkdir(parents=True, exist_ok=True)
Path("data/examples/known_query.fasta").write_text(f">{example.process_id}\n{example.sequence}\n", encoding="ascii")
save_json(Path("data/examples/known_query.json"), {
    "process_id": example.process_id, "sample_id": example.sample_id, "expected_species": example.species,
    "source_dataset_doi": metadata["doi"], "licence": "CC BY 4.0",
    "attribution": metadata["attributionStatement"], "partition": "dev_known",
    "note": "Development example, never an independent final-test result.",
})
print("Generated reports/*.json, docs/第一阶段数据验证报告.md and attributed example query.")
