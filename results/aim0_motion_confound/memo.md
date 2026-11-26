# Aim 0 — 时间窗验证 memo（v1，待审阅）

- 日期：2026-11-27
- 分支：`explore/encoding-dynamics`（main 未动）
- 输入：DANDI 000409 v0.260309.1324；原型 session `4d8c7767`（135 units，478 个非零对比度有效试次）+ 22 个合格 MOs session / 18 只小鼠（本机缓存）
- 代码：[`scripts/aim0_prototype.py`](../scripts/aim0_prototype.py)、[`scripts/aim0_cohort.py`](../scripts/aim0_cohort.py)、[`src/iblmos/`](../src/iblmos/)
- **本 memo 只做窗口验证，不包含任何 encoding/方差分解/几何模型。**

## 结论（一句话）

**判定 B（限定版）**：v1.0 的 80–560 ms 对比度效应可以精确复现，且效应不是纯运动伪影
（RT 匹配后仍显著、运动前窗口内被试层面仍为正）；但"80–560 ms 连续编码窗口"这一说法不成立——
小 session 在运动前窗口 >0.1 s 试次迅速耗尽，无法在运动前窗口内完整复现该 cluster，>~300–400 ms
的晚期分离只能标为"运动相关，不可区分"。**H2/H3 需要按"运动前早期窗口"改写后再冻结 plan-v0.2。**

## 方法（五步，均为描述性条件比较）

1. 精确复现 v1.0：刺激对齐、全部 478 个有效非零对比度试次、20 ms bin、unsmoothed soft 归一化、左右 RMS 分离、log2 对比度斜率。
2. 运动前窗口：每个时间点只保留 `RT > t + 100 ms` 的试次；同时给出每对比度的可用试次 n(t)。
3. 运动 onset 对齐：以 wheel movement onset 为零点，并限制 RT 150–350 ms 使各对比度的刺激时差可比。
4. RT 匹配：左右同对比度 RT 匹配（p10–p90 重叠）与 RT 共同窗口（150–350 ms）。
5. 错误试次：6.25% 对比度错误试次投影到刺激侧–选择侧判别轴。
6. 两个指标：v1.0 的 **raw RMS**；以及噪声校正的 **energy** `Q=mean_i[d_i²−s_Li²/n_L−s_Ri²/n_R]`。
   raw RMS 的采样噪声地板随 n 下降而抬升，因此 premotor 窗口必须用 energy 比较。

## 结果

### 1) 复现（机器精度）

| 项目 | v1.0 参考 | 本分析 |
|---|---|---|
| 22/22 session onset timecourse | — | max abs diff ≤ 9.7e-17 |
| 18 被试 subject slope matrix | — | max abs diff 4.9e-09 |
| 跨被试 cluster（raw, 0–800 ms） | 0.06–0.56 s，mass 140.643686，p=0.0002（5000 置换） | 0.06–0.56 s，mass 140.643690，p=0.0005（2000 置换） |

### 2) raw RMS 在运动前窗口不能用

- 原型 session：naive premotor 斜率 = 原始值的 **5.2 倍**（0.0148 → 0.0762）——这是 n 变小时
  噪声地板抬升造成的伪影，不是效应增强。
- cohort：raw premotor 只剩 0.05 s 一个单 bin（mass 2.7，p=0.02），没有连续 cluster。

### 3) 噪声校正 energy：效应存在，但运动前窗口只能测到早期

| 分析（cohort, 18 被试） | 结果 |
|---|---|
| energy，全部试次 | cluster 0.06–0.68 s，mass 122.1，p=0.0005 |
| energy，RT 150–350 ms 共同窗口 | cluster 0.08–0.54 s，mass 83.6，p=0.0005 |
| energy，运动前窗口（被试层面 80–560 ms 均值） | 14/17 被试为正，Wilcoxon p=5.6e-4；与全试次差 p=0.61 |
| energy，运动前窗口（v1.0 式时间 cluster） | 全被试覆盖仅到 **0.05 s**，≥12 被试到 **0.09 s**；仅 0.08–0.10 s 单 bin（p=0.094），无连续 cluster |

原型 session（135 units）能量指标：premotor 70–310 ms 斜率 0.0079（95% CI 0.0007–0.0150）、
80–560 ms 0.0052（0.0004–0.0100）；运动前 50–300 ms（运动对齐、RT 匹配）斜率 −0.004（CI 含 0）；
RT 共同窗口早期斜率 0.0018（CI 含 0）；左右 RT 匹配后 0.0078（0.0060–0.0096）。

### 4) 运动覆盖（混杂的量化）

- 560 ms 前已开始运动：100% = 90.6%，25% = 82.4%，12.5% = 70.5%，6.25% = 39.5%。
- 80–560 ms 内 100% 对比度剩余试次最低 6.3%；全 4 对比度都 ≥10 trials/侧：原型到 170 ms，cohort 到 30 ms。

### 5) 错误试次（6.25% 对比度，n=51：10 左 / 41 右）

投影到刺激侧 56.9%（p=0.40）；等 n 质心更接近刺激侧 46.3%（CI 37.3–56.9%）。**无结论**：
n 小、且 29/51 落在 right_block，先验/选择/运动无法拆开。整体错误率 24.6%（134/545），不是 6.25%。

## 判定 B（限定版）对计划的含义（建议，待批准后 tag `plan-v0.2`）

1. **H2/H3 改写**：把 "encoding" 限定在运动前早期窗口（建议主窗口 ≤310 ms；基线 −0.35–−0.15 s），
   晚期（>~300–400 ms）改称"运动相关的证据–行动耦合"，不再解释为证据累积。
2. **Aim 1 窗口**：主分析用运动前安全窗口；完整 0–560 ms 只做描述性 reporting；刺激对齐与运动对齐两套结果并报。
3. **主指标**：运动安全窗口内用 noise-corrected energy；raw RMS 只保留作 v1.0 对照。
4. **P1 边界数据已备**（`cohort_session_qc.csv`）：单元数中位 47（20–135，10/22 ≥50）；22 session 合计
   6.25% 对比度错误 664 个、0% 试次 1082 个；**20.5% 的错误因 RT>2 s 被截断**——Aim 1 错误试次分析必须
   显式处理这个选择偏倚。
5. 下一步：审阅本 memo → 修订并冻结 plan-v0.2 → Aim 1 pilot（6 sessions，高低单元数各半）。

## 局限

- 运动只覆盖 wheel kinematics，不等于全部运动（眼动/姿势/whisker 未测）。
- 20 ms bin；cohort 各 session 试次覆盖不均（部分 session 每条件仅 ~10 试次）。
- 错误试次与 0% 试次尚未进入主分析（留给 Aim 1）。
- 运动前窗口的"被试层面为正"依赖各被试可用时间范围不同，不能替代完整的连续 cluster。

## 复现

```powershell
cd D:\Ephys_analysis\ibl-population-dynamics
D:\ANACONDA\envs\neuro\python.exe scripts\aim0_prototype.py
D:\ANACONDA\envs\neuro\python.exe scripts\aim0_cohort.py
```

图：`figures/fig1_original_vs_premotor`、`fig2_available_trials`、`fig3_movement_aligned`、`fig4_cohort_cluster`
表/数字：`tables/`、`stats.json`、`cohort_stats.json`、`params.json`
