# GeroScience 稿件审稿意见（第三轮，针对 manuscript/cover letter docx 修订版）

日期：2026-12-19
审稿角色：GeroScience 匿名审稿人
审稿对象：manuscript_geroscience.docx、cover_letter_geroscience.docx、Supplementary_Methods_S1_geroscience.docx（本轮更新版）+ figures/Fig1–Fig5.png

---

## 结论

**文档层面的 7 项全部落实；图件发现 2 处图与图注矛盾（新问题）。修完 Fig 1、Fig 3 即可提交。**

---

## 一、本轮整改核对

| 上轮问题 | 状态 | 核实结果 |
|---|---|---|
| Orientation 段矛盾 | ✅ 重写到位 | 改为：Perturb-seq 的 aging module 基因在 TF–TF backbone 中无连接边，故 received 列按构造为空；SVZ merged graph 通过 TF→module 相关边把 module 基因作为节点，received 分数依赖罕见的反向 module→TF 支撑——所以退化只出现在部分 SVZ 类型并作为结构发现报告。Results 里同一句已同步。逻辑自洽 |
| S1 Section 编号失效 | ✅ | "Section 2.x" 归零，改为 Results 小节标题；`ref [16]` 已改 `[7]`；S1 docx 已生成，无中文、无 reviewer 字样、无批注/修订 |
| Cover letter "248 words" | ✅ | 改为 228 词，与摘要实测 228（空白分词）一致 |
| Cover letter v2 preprint 声明 | ⚠️ 半改 | 改为 "the preprint record is being updated (v2) to match the present submission"——若 v2 尚未实际提交更新，请改成 "will be posted/updated"，否则核验时查无 v2 仍是被抓的点 |
| pre-specified 口径 | ✅ | 已在下定义："pre-specified (archived in the repository before the corresponding outputs were produced)" |
| 摘要限定语 | ✅ | 改为 "dual-objective in three SVZ types, capacity-only in two, absent in Microglia and Cycling"，与 Table 2 五列对齐 |
| S1 / cover letter 转 docx | ✅ | 两个 docx 均已在目录中生成 |

---

## 二、图件问题（新发现，审稿人打开 PDF 就会看到）

### 1.【须修】Fig 1 的 Microglia / Cycling 面板仍挂着已删的占位候选

打开 Fig1.png 核对：Microglia 面板 inset 写 "selected representatives: **Alx3, Alx4 (0.00)**"，Cycling 面板写 "**Ahr, Ankrd7 (0.00)**"——正是 Table 2 已删掉的两行 placeholder。而 Fig 1 图注写的是 "Insets list the Table 2 flagship representative per type **where an interpretable candidate layer exists** … in the Microglia and Cycling panels … **no interpretable candidate layer exists** (see Table 2)"。图文直接打架。

修法：重生成 Fig 1，这两个面板的 inset 改为 "no interpretable candidate layer (pool-wide scores exactly zero)" 或直接删掉 inset；顺带图注末句有重复的 "pool collapses onto the axis origin (pool-wide scores exactly zero…)" 可并句。

### 2.【须修】Fig 3 图注描述了图上不存在的面板

图注写 "…with the permutation-calibrated joint null (msc empirical p = 0.008; adipo p = 0.25) **and size-stratified panels showing the flat within-size associations**; **SOKM/OSKM labelled**."——但 Fig3.png 实际只有 6 个散点面板（msc 3 个 + adipo 3 个），**没有 size-stratified 面板**，且只标了 SOKM、没有 OSKM。

二者改一：补画 size-stratified 面板（正文 2.3 有该结果），或删掉图注里这一句 / 改为 "size-stratified results reported in text"。

好消息：图上数字与图注完全一致（msc 0.559/0.625/0.432，p = 0.030/0.013/0.108；adipo 0.272/0.229/0.386；empirical p = 0.008/0.250），说明 Fig 3 内容本身没坏，只是图注超前了。

---

## 三、剩余小项

- 图件目录仍是双份（FigN.png 与 figN_…png 完全同体积同时间戳）——上传时只留一套。
- Fig 2、Fig 4、Fig 5 本轮未逐张打开核对（上轮意见只涉及 Fig 1 重生成与 Fig 3 数字，这轮已核 Fig 1、Fig 3）。

---

## 四、结论

正文、S1、cover letter 已达可投状态。把 Fig 1 的两个 inset 去掉（或改标注）、Fig 3 图注与图对齐，另将 cover letter 的 "is being updated" 改成事实状态，即可提交 GeroScience。