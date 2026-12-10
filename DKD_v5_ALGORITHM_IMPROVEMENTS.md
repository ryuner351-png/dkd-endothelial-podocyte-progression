# DKD v5 算法与证据链改进报告

## 结论

v5 没有用更复杂模型强行制造阳性结果，而是优先修正最可能导致错误结论的四类问题：遗传工具变量不稳定、通讯扰动缺少供体级统计、对接缺少重对接与多种子验证、以及“数据库靶点/对接分数”被误写成机制证据。修改后，KDR 仍保留为值得实验验证的核心假说，但不再被称为已证实因果靶点。

## 优先改进一：MR 从“最小 P 值”改为“方向稳定性审计”

### 原问题

原分析只报告 IVW β、P 值和 BH q。KDR–eGFR 虽然 q = 0.0027，但只有两个工具变量，I² = 0.883；仅看 q 值会掩盖工具变量方向冲突。

### 改进

1. 对每个 pQTL 工具变量计算独立 Wald ratio、权重和 F 统计量。
2. 根据 GRCh37 基因窗口 ±1 Mb 标注 cis/trans。
3. 对至少两个工具变量的组合执行 leave-one-out IVW。
4. 检查所有 Wald ratio 是否同向。
5. 将“工具数 ≥2、至少 1 个 cis、方向一致、LOO 稳定、I² < 0.5、q < 0.05”作为方向稳定的探索性标准。

### 结果

- KDR–eGFR 的两个工具变量方向相反，I² = 0.883，LOO 方向不稳定，分类为 `fragile_exploratory`。
- SEMA6A–糖尿病 eGFR 的两个工具变量均为负向，I² = 0，分类为 `directionally_robust_exploratory`。
- KDR 的一个工具变量位于染色体 9 的 ABO 区域，提示可能存在水平多效性或连锁，不能当作 KDR 特异性证据。

### 对论文的影响

MR 只用于优先级排序，不再承担因果结论。正文同时报告 q、I²、cis/trans 和方向审计。

## 优先改进二：通讯扰动从单一均值改为供体级不确定性

### 原问题

原先的 mass-action 通讯分数只比较 3 个 control 和 3 个 disease 供体的均值，模块耦合使用 n = 6 的普通回归 P 值。两种做法都容易把小样本波动误写成机制。

### 改进

1. 在每个细胞内类型内计算 donor pseudobulk。
2. 以 `expm1(ligand) × expm1(receptor)` 计算定向通讯分数。
3. 对 control 与 disease 的均值差执行 10,000 次供体 bootstrap。
4. 执行 3 vs 3 的精确 donor-label permutation 检验。
5. 对通讯分数与 endothelial identity module 的 Pearson/Spearman 相关执行 10,000 次置换。
6. 将 “rescue to control” 改名为 `communication_restoration_proxy`，避免暗示 overexpression 因果作用。

### 结果

- VEGFA–KDR 平均通讯分数：control 1.31，disease 1.13；差值 −0.18；精确置换 P = 0.80。
- 通讯分数与 endothelial identity module 的 Pearson r = 0.63，置换 P = 0.175。
- 结论：该 proxy 未复现为统计学上可分辨的机制变化。

### 对论文的影响

正文把“bulk 关联”和“通讯扰动”分开陈述。前者是跨队列关联，后者是未解析的计算性反事实，不能互相替代。

## 优先改进三：分子对接从单次分数改为可审计的结构优先级

### 原问题

原先只有单次 Vina 分数，缺少共晶配体重对接、重复种子、结构去重、结合口袋接触和失败记录。这样的分数不足以支持候选化合物排序。

### 改进

1. 使用 2OH4 的 GIG 共晶配体做 redocking，并以元素/连接性等价的对称校正重原子 RMSD 判定协议恢复。
2. 对 91 个 unique TCMSP 结构计算 InChIKey，确认没有重复。
3. 记录 3 个 3D 嵌入失败，不用替代结构或伪造结果填补。
4. 先以 exhaustiveness 8 做快速筛选，再以 exhaustiveness 32 和 3 个独立 seed 复核重点候选。
5. 计算 4 Å 接触残基、3.5 Å N/O polar contact 和最低距离矩阵。
6. 保留 GIG 阳性对照和分子量/骨架差异较大的 comparator。

### 结果

- GIG redocking RMSD = 0.86 Å，低于预设 2 Å。
- 88/91 个结构完成快速对接。
- 三种重点候选的平均 docking score：
  - luteolin：−9.60 ± 0.01 kcal/mol
  - quercetin：−9.52 ± 0.003 kcal/mol
  - baicalein：−9.35 ± 0.008 kcal/mol
- 三种候选的最低能量 pose 均接触 CYS917、PHE916、GLU915、GLU883、ASP1044、PHE1045。

### 对论文的影响

对接只支持“结构优先级”和“湿实验候选”，不支持结合亲和力、激动/拮抗、选择性或疗效。GIG 分数仍明显低于公式候选，提示这些天然产物更可能是弱或非 ATP 竞争性作用，必须通过细胞和直接结合实验判断。

## 优先改进四：把分散结果整合为证据阶梯

### 原问题

疾病进展、MR、通讯、公式数据库和对接结果来自不同统计单位。如果混在同一个“机制”段落中，审稿人会把关联、预测和结构分数误读为同一等级的证据。

### 改进

建立统一证据阶梯：

1. MR：遗传优先级，不等同因果。
2. bulk/scRNA：跨队列关联与方向假说。
3. communication perturbation：计算性反事实，不是 GRN 或湿实验。
4. docking：结构占位与候选筛选，不是结合测量。
5. wet-lab protocol：尚未执行，不能生成结果性声明。

同时生成 `computational_evidence_ladder.csv`，为每一行记录估计值、不确定性、样本单位和允许的结论上限。

### 对论文的影响

标题、摘要、Results、Discussion 和 Conclusion 使用同一边界：VEGFA–KDR 是可检验的优先轴，luteolin、quercetin、baicalein 是湿实验候选，而不是已验证药物。

## 其他保留的改进

- GSE209781 作为外部单细胞方向复现；GSE195460 因只有 1 个 control，仅作为描述性敏感性分析。
- 对 bulk 结果继续保留随机效应、I²、外部队列和跨平台归一化敏感性分析。
- 所有失败、零值、小分母和无法估计的结果保留在结果表中，不通过删除样本或更换指标“修复”。
- 新增 Figure 7 和 Figure 8，分别承载证据阶梯/通讯扰动和 docking/候选优先级。

## 未完成但明确标注的事项

- 未进行共定位、条件分析和 UKB-PPP 2023 pQTL 复现。
- 未运行 CellOracle 或其他正式 GRN 虚拟敲除；现有通讯扰动不能冒充这些方法。
- 未进行 MD、MM/PBSA、自由能计算或湿实验。
- 未对 KDR 以外的 VEGFR 家族做实验选择性验证。

这些事项均影响论文的证据等级，但不阻止将当前稿件定位为“多队列计算优先级研究 + 可执行湿实验方案”。
