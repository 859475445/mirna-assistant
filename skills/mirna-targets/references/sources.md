# 库与算法选型
本表是选型依据。在线库未连接，选择真实库时只输出待审批的数据需求，不下载序列、不启动模拟任务。示例采用两个合成 FASTA 集合及两个实际离线程序。以下文献提供方法依据，不是本例的阈值出处。
## 先选来源
1. 项目实测成熟序列优先保留 5′→3′、成熟体 ID、5p/3p、长度、源物种、来源版本和上游计数。只给 ID 需锁定数据库版次并复核完整序列。不能凭同一家族名补序列。明确处理异构体与多重映射后再继续。
2. [miRBase mature.fa](https://www.mirbase.org/download/) 用于多个物种的成熟序列查对，勿使用 hairpin 代替。植物可查 [PmiREN](https://pubmed.ncbi.nlm.nih.gov/42988739/)；动物优先考虑 [MirGeneDB](https://mirgenedb.org/) 的人工整理集。先核验物种覆盖，不用近缘物种自动替代。
## 再选受体与靶库
- 人类可优先考察 [MANE Select](https://www.ncbi.nlm.nih.gov/refseq/MANE/) 代表性转录本，Ensembl 与 RefSeq 配对，适合减少转录本冗余。它是选择规则，仍需确认每个转录本的 3′UTR 是否可用。若关注异构体差异，选 [Ensembl BioMart](https://useast.ensembl.org/Help/Faq?id=215) 或 RefSeq 带版本转录本的完整注释集合。保存基因组构建、注释版本、链方向、转录本与基因映射、区域及缺失清单。
- 目标为植物时按植物物种与转录本版本设计，参考 [Dai 等，psRNATarget](https://pubmed.ncbi.nlm.nih.gov/29718424/)。目标为人类而来源为植物时，保留跨界假说标志，不能只根据来源选植物算法。参见 [跨界证据争议](https://pubmed.ncbi.nlm.nih.gov/38391237/)。
- [miRTarBase 2025](https://pubmed.ncbi.nlm.nih.gov/39578692/) 是实验互作证据资源。需逐条核验物种、成熟序列、靶标、实验体系、证据类型和 PMID，不能将数据库收录自动外推到本研究。没有查证记“未查”，不写“无证据”。
## 算法对应字段
- [John 等，2004](https://pubmed.ncbi.nlm.nih.gov/15502875/) 和 [miRanda 手册](https://www.benoslab.pitt.edu/comir/software/miRanda-3.3a/man/miranda.html)。局部互补配对评分与能量。保留 score 和工具能量，严格模式与阈值写入清单。
- [Rehmsmeier 等，2004](https://pubmed.ncbi.nlm.nih.gov/15383676/)。RNAhybrid 给出双链能量和位置，不伪造 miRanda score。只保留软件在指定约束下的命中。
- [Agarwal 等，2015](https://pubmed.ncbi.nlm.nih.gov/26267216/) 和 [TargetScan 官方说明](https://www.targetscan.org/faqs.Release_7.html)。用于了解哺乳动物靶位上下文及已有预测，未在此包运行。种子家族相同不等同于特定外源成熟序列已有证据。
