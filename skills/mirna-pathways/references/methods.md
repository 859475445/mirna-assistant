# 功能图谱的统计口径与图形选择

上游快照取自 miRNA-Targets.zip，校验值在 lock.json。18 个基因来自全部被搜索的 24 条转录本，合并同一基因的位点和异构体。both 要求同一 miRNA 与基因有两个算法支持。union 保留任一算法。查询集以不同基因为单位，绝不把序列片段当基因。demo.tsv 手工给 SIMG 编号分配了 6 个 KEGG 示范通路及 BP、MF、CC 各 4 个示范词条。编号只用于链接，非真实注释，未传播 GO 父项。

使用超几何上尾 P(X≥k)，前景 n，背景 N，背景词条基因 K，前景命中 k，富集倍数 (k/n)/(K/N)。全 18 项一次 BH 校正，包含零命中。前景等于背景时禁用检验。无排序统计量，不做 GSEA。筛选仅变更图和当前命中数。显著性不按可见条目重算。参考 [GO 官方背景选择](https://geneontology.org/docs/go-enrichment-analysis/) 和 [Wu 等，2021](https://pubmed.ncbi.nlm.nih.gov/34557778/)。

[互作投影偏倚，Bleazard 等](https://pmc.ncbi.nlm.nih.gov/articles/PMC4426843/) 指出随机 miRNA 集也可能产生看似显著的功能结果。真实研究需考虑可检测 miRNA 集、靶标数及选择偏倚，设计匹配的 miRNA 层面经验零分布。仅靠 BH 不能消除此偏倚。

1. 桑基图展示去重的 miRNA、基因、词条三元组。每条组合权重 1，同一配对复用于多个词条时计入多次。参见[应用示例](https://pmc.ncbi.nlm.nih.gov/articles/PMC13312753/)。
2. 气泡横轴为当前可见基因占比，颜色取固定检验结果。基因–功能矩阵辅助追溯。参考 [NCI 可视化示例](https://bioinformatics.ccr.cancer.gov/docs/coding-club/CC2023/FunctionalEnrich_clusterProfiler/)。
3. 重叠热图用当前词条命中基因的交并比，辅助识别冗余。借鉴 [Enrichment Map](https://pubmed.ncbi.nlm.nih.gov/21877285/) 的集合重叠思想，不代表通路间调控或 GO 语义距离。

## 词表
[GO Basic](https://geneontology.org/docs/download-ontology/) 由 Gene Ontology Consortium 提供，采用 [CC BY 4.0](https://geneontology.org/docs/go-citation-policy/)。提取非废弃主编号、名称和命名空间，不含物种基因关联。[KEGG REST](https://www.kegg.jp/kegg/rest/) 取人类通路名称与 ID，info/pathway 为库级日期。遵守[使用范围](https://www.kegg.jp/kegg/legal.html)。页面保存来源和哈希。目录与示例检验范围独立。
