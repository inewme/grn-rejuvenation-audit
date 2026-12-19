# GeroScience 稿件审稿意见（第二轮，针对 manuscript_geroscience.docx 修订版）

日期：2026-12-19
审稿角色：GeroScience 匿名审稿人
审稿对象：manuscript_geroscience.docx（第二轮返回稿）+ Supplementary_Methods_S1_geroscience.md + cover_letter_geroscience.md

---

## 总体判断

上一轮的 4 条 Major 和 8 条 Minor 意见基本全部落实，且落实质量高（不是表面应付：Table 2 删行、摘要限定、Limitations 增补 (xiii)、pre-spec 证据链改写为"两个 commit 相隔两天"、S1 扩到 01–69）。

**但新加的 Orientation 论证段引入了一处逻辑自相矛盾，S1 的交叉引用整体失效，cover letter 有两处可核验的失实——三类修完即可投。**

---

## 一、上一轮意见整改核对

| 上轮意见 | 状态 | 证据 |
|---|---|---|
| M1 退化类型在候选层自相矛盾 | ✅ | Table 2 删去 Microglia/Cycling 两行并加注说明；摘要加 "(interpretable in three SVZ types; none in Microglia and Cycling)"；讨论改为 3 双目标 + 2 容量支持 + 2 缺失；Fig 1 图注同步 |
| M2 方向性不对称无论证 | ⚠️ 加了段，但**新引入矛盾** | 新增 "Orientation of the propagation readout" 段（Methods），理由与 SVZ 自身设定打架，见 II-1 |
| M3 TRRUST 失败的证据等级 | ✅ | Limitations (xiii) 已加，点明同样适用于 SVZ 候选层 |
| M4 pre-spec 证据链 | ✅ | 改为 commit 26cd68b (12-02) → 首个验证输出 commit 929c199 (12-04) 两日链，措辞 "archived-before-analysis rather than formally registered"；引言同步 |
| m1 命名 Appendix→Supplementary Table | ✅ | 已改 "Supplementary Methods S1 (Supplementary Table S2)" |
| m2 S1 覆盖 01–69 | ✅ | S1 md 扩至 01–69，新增 61–69（Perturb-seq、TRRUST、size-normalized、power 审计） |
| m3 figshare DOI | ✅ | 补 doi:10.6084/m9.figshare.30898748（Methods + Data availability） |
| m4 引言首现缺 [7] | ✅ | 引言已引 [7] |
| m5 图件同步 | ⚠️ 待核 | Fig 1/2/4/5 时间戳 12/18–19，**Fig 3 仍为 12/05**，见 II-6 |
| m6 Methods 过长 | ✅ | Perturb-seq 预处理与 TRRUST 构造下沉 S1 |
| m7 摘要 OSKM 双重展开 | ✅ | 已简化 |
| 引用重排 | ✅ | 新编号 [1]–[18] 首现顺序脚本验证严格递增；[7] Sengstack、[8] Leiden、[13] NetID、[16] TRRUST 全部对应 |
| 干净度 | ✅ | 无批注、无修订、无宏；作者名/ORCID/邮箱/Zenodo 全部真实值，无占位符 |

---

## 二、新发现的问题（按优先级）

### 1.【Major·新导入】Orientation 段的理由与 SVZ 自身设定矛盾

新段写："The factor-level validation uses the forward orientation because its aging module consists of **non-TF genes that cannot receive propagation as network nodes**, which makes the received orientation degenerate there by construction."

但 SVZ 的 aging module **同样是 non-TF 基因**（"Module genes are not TFs, so TF→module edges were added by expression correlation only"），却以 received orientation 为主检验且在 5/7 类型非零。审稿人一眼会抓：若 non-TF 就使 received 退化，SVZ 的 Table 2 分数从何而来？

真实原因应写成**该图里缺少 reverse module→TF 支撑边（退化的实测事实）**，而非"non-TF 节点不能接收传播"。同句在 Results（"the reverse received orientation is degenerate for a non-TF aging module"）重复，两处一起改。

### 2.【Major】S1 的交叉引用对新版正文全部失效

- S1 中 "Section 2.1"–"Section 2.8" 共 50 处，而 GeroScience 版正文的 Results 小节**没有编号**（只有标题文本）。
- S1 第 203 行 "63_pdx_prep.py — merges raw-count matrix of **ref [16]**"——新编号里 [16] 是 TRRUST，Sengstack 是 **[7]**，这是 SCLS 版旧编号残留。

修法：搜索替换 "Section 2.x" 为小节标题（或给 Results 小节加回编号）；逐条核对 S1 里所有 [n] 引用。

### 3.【Minor，但可被编辑部核验】Cover letter 两处失实

- (a) 写 "unstructured abstract of **248 words**"——实测 214 词（按空白分词 229），改为实测值。
- (b) 写 "**a v2 preprint** corresponding to the present submission **has been posted** on the same record"——但正文 Preprint 声明只引 v1。若 v2 尚未挂出则是虚假声明：要么挂出 v2 并同步正文，要么删掉这句。

### 4.【Minor】"pre-specified" 与 "archived-before-analysis" 并存

Methods 新定义说 "we describe the design as archived-before-analysis rather than formally registered"，但正文另有 6 处仍用 "pre-specified"（图 2 图注、Limitations (iii)、Methods 状态句等），S1 开头也写 "pre-specified back-validation"。

建议首次出现处定义一次（如 "pre-specified (archived in the repository before the corresponding outputs were produced)"），之后统一。

### 5.【Minor】摘要限定语仍不完整

"interpretable in three SVZ types; none in Microglia and Cycling" 把 OPC/Neuroblast 的"部分可解释"悬空了——讨论明确是 3 双目标 + 2 容量支持 + 2 缺失。

建议改为 "(dual-objective in three SVZ types, capacity-only in two, absent in Microglia and Cycling)"，与 Table 2 五列严格对齐。

### 6.【需核实】Fig 3 未随管线修复重新生成？

figures 目录里 Fig1/2/4/5 的时间戳都是 12/18–19，唯 Fig 3 是 12/05（早于 self-loop 修正与 Pareto 重跑）。

请打开确认图上数字与当前 Fig 3 图注（ρ = 0.559/0.625/0.432 等）一致；另外五个图各存了两份（FigN.png 与描述性文件名，内容相同），上传时只留一套。

### 7.【交付格式】S1 与 cover letter 目前只有 .md

S1 无 docx，cover letter 刚生成 docx。GeroScience 上传需 docx/PDF；S1 直接复用 SCLS 包里的 docx 模板转换即可。

---

## 三、结论

主体内容、表格、引用、数字一致性、干净度都已达标，M1/M3/M4 与全部 Minor 的落实质量高于一般返修。

剩下 3 件纯机械活：

1. 重写 Orientation 的两句话（真正的逻辑点在那一段，别绕）；
2. S1 的 Section 编号 + [16]→[7]；
3. cover letter 的 248 词与 v2 preprint 声明。

再核一眼 Fig 3 并把 S1 转成 docx，就可以提交 GeroScience 了。