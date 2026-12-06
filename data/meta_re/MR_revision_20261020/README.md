# 使用说明

先读 MR_review_CN.md，其中给出针对审稿人1第2问、审稿人4第3问的结论和修改建议。

所有新文件位于本目录。旧的 manuscript、re.doc、MR.R 与 meta 内文件保持不变。脚本只把新结果写入本目录的独立运行文件夹，不覆盖旧结果。

## 文件用途

| 文件 | 用途 | 本次验证状态 |
|---|---|---|
| 01_MR_diagnostics.R | 接续MR.R对象结构，或直接读旧缓存；主估计、BH/Bonferroni、Q/Egger、按工具数执行留一法 | 已用真实缓存运行并与原估计核对 |
| 02_refresh_outcomes.R | 从完整暴露表重新获取四个结局，各自保存缓存与诊断；关闭自动代理 | 语法检查通过，尚未真实联网执行 |
| 03_prepare_coloc.R | 下载PPL完整区域候选数据并生成元数据核对清单 | 语法检查通过，尚未真实联网执行 |
| 04_run_coloc.R | 校验输入、执行coloc.abf及先验敏感性、区域图 | 模拟数据功能测试通过；没有真实PPL共定位结果 |
| 05_rebuild_cis_instruments.R | 87候选基因重新映射，显式cis筛选及LD clumping | 语法检查通过，尚未真实联网执行 |
| VALIDATION.txt | 本次验证范围与真实诊断目录位置 | 已生成 |
| validate_revision.R | 代码质量验证工具，不是论文分析入口 | 已运行 |
| validation_synthetic_NOT_PDAC_RESULTS | 模拟共定位测试文件 | 禁止作为论文结果 |
| R_library | 此次新增coloc及其缺失依赖的隔离安装位置 | 不改变原有包库 |

## 最容易开始的方式

在RStudio打开01_MR_diagnostics.R，从顶部顺序运行。函数定义、for循环、if代码块必须整体选中运行；其余语句可逐行执行。不要只选取函数体中的某一行。

也可运行：

```r
root <- "D:/study/bioinformatics/resource/PDAC_resis/data/meta_re/MR_revision_20261020"
source(file.path(root, "01_MR_diagnostics.R"), encoding = "UTF-8")
```

它可以在新会话直接运行，不要求先重跑原MR.R。原MR.R会写回旧目录，所以不建议为本次修订重新执行原脚本。若有当前会话新生成且身份已核对的harmonised_dat，可在01定义完analyse_mr后运行：

```r
unique(harmonised_dat$id.outcome)
session_result <- analyse_mr(harmonised_dat, "verified_current_session")
```

01默认使用磁盘缓存，避免全局对象意外来自其他队列。它不会把已筛选的result1.Rdata当作完整数据。

## 正式重分析的推荐顺序

在同一R会话按01 → 05 → 02 → 03 → 04运行。05会把新cis工具表赋给exposure_master，02接着使用此表。若只想复核旧工具集合，则跳过05，但必须在Methods说明尚未重新验证cis和LD筛选。

```r
source(file.path(root, "01_MR_diagnostics.R"), encoding = "UTF-8")
source(file.path(root, "05_rebuild_cis_instruments.R"), encoding = "UTF-8")
source(file.path(root, "02_refresh_outcomes.R"), encoding = "UTF-8")
source(file.path(root, "03_prepare_coloc.R"), encoding = "UTF-8")
# 此处先核对03生成的metadata_review.csv和区域覆盖，再运行04。
source(file.path(root, "04_run_coloc.R"), encoding = "UTF-8")
```

不要不看中间状态直接一次性提交以上全部行。05的rebuild_status.csv、02的fetch_status.csv和03的download_status.csv会列出失败项；失败不是阴性结果。如果重建失败，不能把剩余少数成功基因的结果称为完整87基因分析。

如果05之后重启过R，先运行01加载函数，再读05产生的新表，然后运行02：

```r
# 将下面路径替换为05实际生成目录；不要用原meta目录文件代替。
exposure_master <- readRDS("D:/study/bioinformatics/resource/PDAC_resis/data/meta_re/MR_revision_20261020/cis_rebuild_实际目录名/exposure_master_cis.rds")
```

## 联网与软件

这台电脑的原用户包库中已有TwoSampleMR 0.7.0、ieugwasr 1.1.0.9000等，01已自动考虑该库。本次把coloc及缺少的依赖安装到新的R_library目录。请以每次生成的sessionInfo.txt记录版本。

02、03、05需要本地R会话可读取OPENGWAS_JWT。只在你自己的R环境配置凭证，不要将token贴到聊天或脚本中。可先检查：

```r
nzchar(ieugwasr::get_opengwas_jwt())
```

返回TRUE只证明本地读到了值，不代表token未过期或API额度充足。API报错、限流、无数据时检查状态表，按服务提示恢复；不要把部分下载当作完整数据。

若在另一台电脑缺包，TwoSampleMR官方安装方式为：

```r
install.packages("TwoSampleMR", repos = c("https://mrcieu.r-universe.dev", "https://cloud.r-project.org"))
```

本次脚本不在每次运行时自动更新现有软件。

## 共定位数据核对清单怎么填

03每次创建coloc_inputs_开头的新目录，其中包含region.csv、dataset_metadata.txt、各数据集的区域CSV和metadata_review.csv。04默认选择最近一次目录；若要用较早的已核对数据，在04中直接指定INPUT_DIR。

仅在根据原始研究和区域数据完成核实后填写：

- `build_verified=TRUE`：确实为GRCh37，坐标与region.csv相符。
- `dense_unfiltered_verified=TRUE`：完整区域中所有可用检验变异，而不是显著eQTL表、clumped表或top hits。没有依据时保留FALSE。
- `tissue_or_phenotype`、`ancestry`、`source`：真实组织/结局、祖源与数据版本或链接。
- 结局`effect_scale=logOR`：仅在beta确实是log(OR)时填写；若源文件是OR，先按其SE定义正确转换。
- 暴露`sdY_mode=known`且填写有来源的正数`sdY`；或`sdY_mode=estimate`，提供核实的N和每SNP的eaf。不能无依据填1或把每个SNP不同的N强行当成相同。
- `ncase`、`ncontrol`填写真实值，不能用总样本量的一半代替。

如果API没有完整区域数据，将原研究的本地完整统计表规范为以下列，再在清单中修改file/source：

```text
SNP,chr,pos,effect_allele,other_allele,beta,se,pval,eaf,N
```

其中pval是未校正关联P值，eaf是效应等位基因频率，N是该SNP的样本量；无法获得的非必需字段可以为空，但beta/se/变异身份必须完整。不要把Z直接当beta；若只有Z，必须依据原数据处理说明正确重构尺度，或换用支持该输入的预先说明方法。

03会尝试区域查询，但并不保证OpenGWAS源数据完整。04故意在清单未核对、区域稀疏、版本/等位基因不一致或sdY无依据时停止。这属于数据要求，不是代码故障。

## 看哪些结果

真实诊断结果目录路径在VALIDATION.txt末尾。每个队列子目录中优先看：

1. PPL_primary.csv：主估计及校正结果。
2. diagnostics_all_genes.csv：Q、Egger截距、适用状态；PPL的空值是不可估计。
3. primary_all_genes.csv：全部基因主检验，不能只摘显著行。
4. PPL_instrument_tracking.csv（上层目录）：两个上游工具如何保留或缺失。
5. *_leave_one_out.pdf/csv：只有至少两个工具的基因才产生；不应出现假造的单SNP PPL留一图。

真实共定位完成后看coloc_status.csv及coloc_summary_all_priors.csv，再检查区域图与覆盖表。没有这一步的真实结果，就不能在回复中宣称已完成PPL共定位。

当前已有多个diagnostics_目录，是调试与修正后的独立验证运行；数值一致。以VALIDATION.txt指向的最后验证版本为准。模拟目录中的高PP.H4仅用于验证程序，不属于任何PPL/PDAC发现。
