### 与已发表结果一致

本项目的 8 个样本与 Bioconductor `airway` 数据集相同，原始研究为 Himes 等（*PLoS One* 2014）。已知的结果在本次分析中全部重现：

- 糖皮质激素的经典直接靶基因均显著上调：**DUSP1**（收缩后 log2FC 2.94，padj 1.9×10⁻¹²⁴）、**KLF15**（4.38，1.8×10⁻⁸⁵）、**PER1**（3.21，3.0×10⁻⁷⁹）、**ZBTB16**（7.38，1.4×10⁻⁵⁸）、**FKBP5**（3.95，2.1×10⁻²⁶）、**TSC22D3/GILZ**（3.13，2.2×10⁻¹⁹）。
- 原研究重点验证的 **CRISPLD2** 显著上调（2.60，padj 1.1×10⁻⁴³）。
- 最显著的两个基因 **CACNB2** 与 **SPARCL1**，也是 DESeq2 官方教程在同一数据上排在最前面的基因。

设计公式 `~ cell_line + treatment` 把 4 个供体细胞系作为配对因素，比较的是同一细胞系处理前后的变化。

### 功能解读

- **炎症相关信号下调**。下调基因最显著富集的两条 KEGG 通路是 cytokine-cytokine receptor interaction（CXCL12、TSLP、LIF、IL12A、TNFSF10、TNFSF13B、TNFSF15 等 19 个基因）和 inflammatory mediator regulation of TRP channels（BDKRB1、BDKRB2、TRPA1、PLA2G4A 等 15 个基因）。TSLP 是哮喘上游的关键细胞因子，缓激肽受体 BDKRB1/2 与气道高反应性有关，这与糖皮质激素治疗哮喘的作用方向一致。
- **平滑肌收缩与细胞外基质相关基因上调**。上调基因富集于 muscle system process、extracellular matrix organization，以及 KEGG 的 cytoskeleton in muscle cells（LMOD1、SYNPO2、PDLIM5、COL4A1、COL4A4、LAMA2、NID1 等 18 个基因）。
- **代谢程序激活**。FOXO1、FOXO3、PPARG、LEP 上调；Hallmark GSEA 中 Adipogenesis（NES 2.01）和 Fatty acid metabolism（NES 1.65）为正向富集，是糖皮质激素已知的代谢效应。
- **TNFα/NF-κB 基因集为正向富集（NES 1.78），不代表炎症被激活**。该基因集的 leading-edge 基因包括 DUSP1、PER1、NR4A3、CEBPD、KLF6、KLF9 等，它们是糖皮质激素直接诱导的基因，其中 DUSP1 等对炎症信号起负反馈作用。

### 小结

地塞米松处理 18 小时在气道平滑肌细胞中引起 873 个基因的显著变化（上调 452，下调 421）。上调的主体是糖皮质激素受体的直接靶基因和代谢相关基因，下调的主体是细胞因子与炎症介质相关基因。
