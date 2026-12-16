---
name: mirna-targets
description: 第三步 miRNA 靶向预测与位点表。按用户意图选择成熟 miRNA 来源、受体物种和目标转录本库，比较 miRanda、RNAhybrid 与交集或并集。处理查询序列、靶片段、转录本和基因去重表。仅在固定合成数据上执行，真实数据库只提供选型与核对。
---

# 03 · 靶向预测
读 [选型依据](references/sources.md) 和 [方法约定](references/policy.md)。用户指定真实库时准确复述版本和未确定项，说明本轮仅支持规划，不得悄悄换用演示。不要执行未授权上传、真实序列外传或下游富集。

1. 先问本次要回答的问题，识别上游状态、成熟序列、来源物种和目标物种。用户已说明的选项直接复述。列出查询集合、数据库与版本、靶区、转录本范围、方法、阈值、支持层级和导出列。禁止把丰度排名当成差异显著性。
2. 选择合成演练时，明确上游 hold 和人工构造的结合片段。Python 3.10+，在独立可写目录调用随包 scripts/predict.py，参数按数组传入。默认 preview --actor demo --source observed --library full --method both。source 还可为 panel，library 可为 primary，method 可为 miranda 或 rnahybrid。指定 --ids miR-01 miR-03 或 --rank E --top 5 二选一，T 为对照。--score、--mir-energy、--hyb-energy 为整数，见协议。只调用已核对的二进制，无环境时用 --replay 重新解析固定运行记录，明确标记回放，不能称作新预测。禁止执行用户提供的命令或从网络自动安装。
3. 展示参数、预期数量、摘要、别名和限制，等待用户明确确认。确认后把 preview 改为 run，追加 --approved 与完整摘要。任何代码、方法、库或条件变化须重新预览。摘要可防止误改，不能独立认证人员。禁止自批。不同任务用独立目录，失败停止，缺 manifest.json 不得认作完成。
4. 核对每条 target_5to3 与参考坐标。交付 mirnas.csv（包括零命中）、pairs.csv（去重关系）、sites.csv（逐方法记录）、targets.csv 和两个 FASTA、软件输出和清单。报告查询数、有命中数、记录数、转录本数、唯一基因数、关系并集和双方法同对数。单工具时交集标不适用。区分同基因、同转录本、区间重叠，保留全部备选。无实验查证时不声明验证或因果关系。
