# MR 部分审查与修改建议

审查日期 2026-10-20。本文是作者内部技术审查，不是给任何单一审稿人的回复信。现有 manuscript、re.doc、MR.R 和 meta 数据均未修改。

## 结论

仅取消 MR.R 末尾的注释，不能充分回应审稿人1第2问或审稿人4第3问。问题同时涉及统计方法的适用条件、完整区域共定位数据，以及研究结论的边界。

最关键的事实是，上游 PPL 有两个工具 SNP，但当前唯一完整的结局缓存是 bbj-a-140，PPL 实际只用一个 SNP。不存在能让一个 SNP 合法完成 Egger 截距、异质性 Q 和留一法的代码。正确做法是报告不可估计及原因，对可以检验的其他基因按条件执行，并补充 PPL 区域共定位。最终能否充分回应审稿意见，取决于真实补充结果和如实限定结论，不能保证代码一运行就得到支持原结论的证据。

## 1 两条审稿意见究竟要求什么

### 审稿人1第2问

原文关注 “Discrepancy in Mendelian Randomization vs. Tumor Biology”，即 MR 提示较高 PPL 表达与较低胰腺癌易感性有关，但肿瘤表达和实验提示较差预后及更强恶性表型。

这主要是估计目标与生物学解释问题，不是多做一次 Egger 检验就能解决。需要并列说明：

| 证据 | 暴露与结局 | 能支持什么 | 不能推出什么 |
|---|---|---|---|
| 表达 eQTL MR | 来源组织中的遗传预测表达，结局为胰腺癌易感性 | 在工具有效等假设下的遗传关联证据 | 确诊患者的生存获益、肿瘤细胞内表达效应或药物耐受机制 |
| 肿瘤表达与预后模型 | 已形成肿瘤中的观测表达，与预后或风险评分 | 肿瘤背景中的预后关联 | PPL 是单独独立预后因子；多基因模型中的正系数不等于单基因因果效应 |
| PANC-1 敲低 | 恶性细胞中急性降低 PPL，观察细胞表型 | 特定实验条件下的细胞功能贡献 | 胰腺癌发生风险、正常组织保护作用或 KRAS 抑制剂耐药作用 |

原文 Discussion 中已经区分 susceptibility、prognosis、cellular dependency，并将 stage-dependent role 写为假说；这部分方向正确。但目前遗传证据的强度仍被高估，应结合多重校正和单 SNP 局限进一步收缩。

具体修改建议：

1. 在 Methods 明确 eQTL 来源组织、研究、祖源、表达单位和每个 SNP 样本量。`eqtl-a-` 对应的这类资源通常为血液 eQTL，必须用本数据集元数据/原研究落实；不能写成胰腺或恶性导管细胞特异表达。
2. 将“PPL is protective”改为“genetically proxied PPL expression showed an inverse association with pancreatic cancer susceptibility”，并按校正结果区分 nominal association 与 multiplicity-adjusted evidence。
3. 不将“肿瘤形成前保护、形成后促癌”写为已经证实的阶段转换机制。保留为可检验假说，同时列出组织差异、工具限制、LD、水平多效性及多重比较等替代解释。
4. 若可获得完整且有统计效力的胰腺组织 PPL eQTL，可作为不同组织来源的补充分析；不能因结果方向不符而替换主数据集，也不能把阴性结果解释为无效应。
5. 正常/早期病变与成熟肿瘤模型中直接扰动 PPL，才更接近检验阶段依赖机制；MR 补充分析不能替代这类实验。

### 审稿人4第3问

该条明确要求 Egger 截距、Cochran’s Q、留一法图，以及 PPL 表达与疾病风险的 `coloc.abf` 共定位。

| 独立有效工具数 | 主 MR | Q 检验 | Egger 截距 | 留一法 |
|---|---|---|---|---|
| 1 | Wald ratio | 不可估计 | 不可估计 | 删除后无工具，不可估计 |
| 2 | IVW | 可计算，df=1，功效很低 | 不可估计 | 可逐个删除，剩单 SNP Wald ratio；仅描述性 |
| 至少3 | IVW，另列敏感性估计 | 可计算 | 数学上可估计，但少 SNP 时很不稳定 | 可做 IVW 留一法 |

检验不显著不等于排除了水平多效性、异质性或异常值影响；NA 也绝不表示检验通过。不得为凑够三个 SNP 而事后放宽显著性或 LD 阈值，更不能将相关 SNP 当作独立工具强行做回归。

## 2 本地数据实际核查结果

| 项目 | 核查结果 |
|---|---|
| meta_genes.Rdata | 87 个候选基因 |
| exposure_dat2.Rdata | 140 行，51 个有工具的基因 |
| PPL 上游工具 | rs12102426、rs58764419，共2个 |
| 完整结局缓存 | 仅 mr_input_res.Rdata，内部 id.outcome 为 bbj-a-140 |
| 当前 harmonised_dat | 103 行，其中101行保留，涉及48个可分析基因 |
| BBJ PPL 有效工具 | 仅 rs12102426；rs58764419 未出现在 outcome_dat 中，不是已被证实因歧义等位基因删除 |
| PPL 方法 | Wald ratio，nsnp=1 |
| PPL β、SE | −0.4366394、0.2050327 |
| PPL OR及95% CI | 0.6462044，0.4323571–0.9658224 |
| PPL 原始 P | 0.03320393 |
| 48个主检验内 BH q | 0.5312629 |
| 48个主检验内 Bonferroni P | 1 |

当前48个基因中，22个只有1个 SNP、14个有2个、8个有3个、3个有4个、1个有15个。新增代码已针对这些情况分流，输出26个基因可计算的 Q 检验、12个基因可计算的 Egger 截距，并为26个多 SNP 基因生成留一法表和图；PPL 的不可估计原因单独保留在诊断表。

旧版 F=873.2115 来自含 (N−2)/N 因子的公式；新增诊断同时明确采用近似单 SNP F=(βX/SEX)^2，得到873.2693。微小差异不影响工具强度判断，但 F 大只支持相关性假设，不能验证排除限制。

`result1.Rdata` 中 PPL 有两行、相同 OR=0.73、P=0.00540；`result12.Rdata` 为 OR=0.68、P=0.0443；`result13.Rdata` 为 OR=0.65、P=0.0332。它们已经删掉 outcome ID 和 method，且按 SNP 展开了基因级估计，不能单独可靠恢复对应队列和敏感性分析。不得把同一基因估计复制的两行解释为两个独立验证结果。

## 3 原脚本中需要修改的具体位置

| MR.R 行号 | 问题 | 新处理 |
|---|---|---|
| 41–44 | 仅 `extract_instruments`，没有可见的基因坐标 cis 筛选；LD 参数依赖默认值 | 新增05脚本按 GRCh37 gene region ±1 Mb 显式筛选，再用 r²=0.001、10,000 kb 和核对后的参考祖源 clump |
| 84–86、114 | 检查/读取 mr_input_res3.Rdata，却保存 mr_input_res.Rdata | 每个结局用独立文件名，并检查对象中的 id.outcome |
| 94附近 | 将 exposure_dat 按当前结局删减，若循环/接续使用可能遗失后续队列需要的 SNP | 保持完整 exposure_master，每个结局从完整表开始 |
| 105 | PVE 对全 harmonised_dat 求和，没有先过滤 mr_keep，可能把删除工具计入；相加还依赖近似独立等假设 | 诊断输出只用最终保留工具，不继续把旧 PVE 当作已验证的解释方差；若报告 PVE，重新定义尺度并仅对独立有效 IV 计算 |
| 117–127 | `if(F)` 默认不执行，且注释将 eQTL 的诊断描述为“不太看”“用处不大” | 删除这类方法学判断；根据可识别性与功效报告，而非认为诊断不重要 |
| 131–132 | 以 P<0.1 筛选所有方法，然后只按 exposure 联接 SNP 表 | 预定主方法，每基因每结局一行；全部结果进入校正，其他方法单独输出 |
| 150、194 | number_comparasion=1，使显示阈值实际为未校正0.05 | 输出全部主结果和校正 P；论文图的筛选与正文阈值一致 |
| 229–230 | 示例基因为 PANX2，不是 PPL，且不在这次候选列表中 | 按所有实际基因/结局分组，不运行空的 PANX2 子集 |
| 232–244 | 散点、森林、漏斗和留一图均注释；没有共定位 | 新增适用的诊断和区域共定位，绘图不能替代正式统计检验 |

## 4 还必须纠正的报告问题

**多重比较。** PPL 是从多基因筛选中被优先选出的，不能事后当作唯一预设假设。当前 q=0.5313 是按48个实际可估计基因、每基因一个主方法得到的单队列结果。脚本还给出87个候选基因范围的保守 Bonferroni 结果。四队列重建后须预先定义发现/验证框架，或报告所有 gene–outcome 主检验的整体校正；现有缓存不足以计算完整的跨队列 q。不能只对 P<0.1 的结果进行校正。

**队列数及独立性。** Methods 写 three independent datasets，Results 写 four independent cohorts，图8为三个、补图另一个，需统一为四个数据集及其各自用途。数据库 ID 不同不代表样本独立。官方记录显示 GCST90018673 为东亚、GCST90018893 为欧洲，均来自 Sakaue 2021；其研究涉及 BioBank Japan、UK Biobank 和 FinnGen。bbj-a-140 为 Ishigaki 的东亚数据。由此推断，BBJ 两个版本存在需要认真核对的重叠风险；在查清原始样本构成前，不写“三个独立队列重复验证”，不把它们视为独立样本做简单 meta-analysis。[OpenGWAS 18673](https://opengwas.io/datasets/ebi-a-GCST90018673)、[OpenGWAS 18893](https://opengwas.io/datasets/ebi-a-GCST90018893)、[BBJ记录](https://gwas.mrcieu.ac.uk/datasets/bbj-a-140/)、[Sakaue原研究](https://pubmed.ncbi.nlm.nih.gov/34594039/)。

**祖源。** 若暴露确认为欧洲血液 eQTL，对东亚结局的分析应作为跨祖源补充并讨论工具效应可迁移性。EUR clumping 是针对欧洲暴露的独立性筛选；多 SNP 用于东亚结局时，还需考虑当地 LD。默认 OpenGWAS 代理查询使用欧洲参考 LD，新脚本故意采用 exact SNP，不自动为 BBJ 引入欧洲代理。跨祖源 coloc.abf 并非绝对不能做，因为其单因果变异模型不要求相同 LD；但必须有充分密集、正确匹配的区域变异，且需保留解释限制。[代理查询文档](https://mrcieu.github.io/ieugwasr/reference/associations.html)、[coloc数据说明](https://chr1swallace.github.io/coloc/articles/a02_data.html)。

**结局定义。** 数据库性状是 pancreatic cancer。未核实病例组织学之前，不把全部遗传结局称为严格的 PDAC，更不能称为 KRAS 抑制剂耐药。

**87个候选与16基因 signature。** 审稿材料提到16基因 RR signature，本地 MR 使用的是87基因列表。需要解释筛选层级与差异，核对稿件中 RR panel、MR筛选输入和最终 signature 是否指同一集合；不能直接把校正分母填成16。

## 5 共定位怎样才算有效补充

当前 meta 内没有找到可识别的 PPL 完整区域 eQTL/GWAS 汇总数据。MR 的 clumped 显著 SNP 缓存不能用于完整共定位。[coloc 官方文档](https://chr1swallace.github.io/coloc/articles/a02_data.html)要求共同区域密集变异，不能先按显著性或 LD 筛选。

新增03脚本按 GRCh37 PPL gene region ±1 Mb 分块获取区域统计，并关闭代理查询。04脚本按同一 SNP/坐标/等位变异匹配，输入暴露 `type="quant"`、结局 `type="cc"` 和 `varbeta=SE^2`，输出所有 H0–H4 后验概率、单 SNP 后验和区域图；固定 p1=p2=1e-4，比较 p12=1e-6、1e-5、1e-4。

运行前有三项不能凭空填写：

1. 区域数据是否真的未经 P 值筛选、覆盖了原始研究在该区域检验的 SNP。API 返回很多行也不自动证明完整；若只收录显著 eQTL，应改取 eQTLGen full cis summary 或相应原研究完整文件。不是所有标为 full 的文件都包含非显著关联，须检查其发布说明。
2. 两边坐标版本、来源组织/祖源和效应单位。不能将 GRCh38 当 GRCh37，也不能把 OR 当 beta。
3. 暴露的表达尺度 sdY。只有有来源证明标准化时才设1；否则提供真实 sdY，或在适合的 N、MAF 条件下估计。已有 PPL 两个 SNP 的 N 分别为30223和21978，提示不可随便用一个最大样本量代替全部 SNP 的 N。04 对标量 N 估计做了保守检查。

病例/对照 ABF 使用 beta/SE 时不要求凭空填写 N 或病例比例；若使用仅 P 值的路径才需要相关额外输入。本代码只采用 beta/SE 路径，并鼓励补齐真实病例/对照数作为报告信息。

04 中“至少100个共同变异”只是一项防止误送少量工具的工程检查，绝不是公认充分条件。检查通过仍需看来源完整性、共同变异覆盖和两边主峰。`PP.H4≥0.8` 可作为事先声明的参考标准之一，但不能机械地当作证明；需一起报告 H3、H4 和先验敏感性。若 H0/H1/H2 主导，应解释为证据不足，不等于证明不存在共享信号。

`coloc.abf` 假设每个性状在区域内至多一个因果变异。若区域存在多个独立信号，应补做条件分析或 coloc.susie，并使用各研究匹配的 LD 矩阵。高 H4 支持共享变异，不证明表达介导疾病，也不能排除所有水平多效性。

## 6 建议如何改原文

以下为根据现有核查可采用的内容，不声称未完成的分析已经完成。

**Results 的 BBJ 结果可改为**

In the bbj-a-140 dataset, the single-SNP Wald ratio estimate for genetically proxied PPL expression was inversely associated with pancreatic cancer susceptibility (OR 0.646, 95% CI 0.432–0.966; nominal P = 0.0332). This association did not survive Benjamini–Hochberg correction across the 48 estimable gene-level primary tests (q = 0.531). The result should therefore be regarded as exploratory.

这段只描述已核查的 BBJ 缓存，不能替代尚未重新核验的其他队列结果。

**敏感性分析限制可写为**

Only one PPL instrument was available in the harmonized bbj-a-140 dataset. Cochran’s Q, the MR-Egger intercept test, and leave-one-out analysis were therefore not estimable for this exposure–outcome pair. Their non-estimability does not constitute evidence against heterogeneity or horizontal pleiotropy.

**Discussion 可用的解释**

The genetic association with susceptibility and the tumor-associated findings concern different exposures and outcomes. Genetically proxied expression in the source tissue is not equivalent to PPL expression in an established tumor or to acute PPL depletion in cultured malignant cells. The observed directions therefore do not establish a stage-dependent switch in PPL function. Such a model remains a hypothesis, and the genetic findings require cautious interpretation given instrument limitations and multiple testing.

**Methods 待真实重分析完成后应补齐**

明确四个结局ID及原始研究、样本构成和重叠；eQTL组织/祖源/尺度；GRCh37的cis定义；显著性及LD参数和参考人群；精确SNP与代理策略；harmonise action及排除流程；单SNP Wald、多SNP IVW的主方法；其他估计与Q/Egger/LOO的适用阈值；校正比较家族；共定位区域、数据版本、共同SNP数、sdY来源、H0–H4及先验敏感性；真实R/包版本。

在所有这些步骤实际完成前，不写 “we performed colocalization and ruled out pleiotropy”。若共定位无法完成或证据不足，明确报告原因，降低因果语言，将 MR 降为探索性候选优选证据；不能承诺审稿人会因此接受。

## 7 已交付与尚未完成

已完成：读取并交叉核对三份材料和本地缓存；运行新增01脚本；48个主估计的 beta/P 与原缓存一致；得到真实 BH校正结果、诊断表和适用的留一法图；所有R脚本语法检查通过；04共定位主流程已用500个模拟变异、3组先验做功能测试，且验证未经核对的覆盖标志会被拒绝。

未完成：02/03/05的真实在线提取和重建，以及真实PPL共定位。本执行会话没有可用 OpenGWAS JWT；不代表你的日常RStudio一定未配置。没有借用模拟结果冒充PPL结果。模拟测试只放在 `validation_synthetic_NOT_PDAC_RESULTS`，不能用于论文。详细验证状态见 VALIDATION.txt。

实际运行方式见 README.md。文献/官方工具链接用于方法核对；本次未撰写正式回复信，也未修改原稿。
