# CSF 补实验 MATLAB 工程

本工程用于论文 *Selection Stability in Greedy Quadratic-Manifold Reduction under Structured Observation Corruption*。包含完整 ReportFix 源码和补实验入口。解压到独立目录，进入该目录运行。建议使用原主实验的 MATLAB R2025a。代码使用基础 MATLAB，图形导出依赖 MATLAB 图形环境。

## 1. 运行顺序

```matlab
which RUN_CSF_SUPPLEMENT -all
which CSF_RUN_CASE -all
CHECK_CSF_BURGERS();

root = fullfile(pwd,'CSF_supplement_results');
S = RUN_CSF_SUPPLEMENT('smoke',root,false);
O = RUN_CSF_SUPPLEMENT('oscillator',root);
B = RUN_CSF_SUPPLEMENT('matched',root);
D = RUN_CSF_SUPPLEMENT('replicate',root);
```

- `smoke` 使用小网格运行 3 个情形、9 个方法、两个维数和 3 条留出轨迹，预期产生 162 条测试记录。它核验拟合来源、评分来源、固定 POD 方向和零候选评分次数，同时输出振子扫描 CSV。小网格结果用于检查流程。
- `oscillator` 生成 `oscillator_scan.csv` 和 `oscillator_certificate.pdf`。第三个参数设为 `false` 时只导出 CSV。
- `matched` 使用原主实验划分 1957，沿用 128 网格、16 组、$r=6$、$m=16$、$H=4$ 及原故障种子。场景是 clean、spatial、joint、iid_joint。干净场景运行一次，其余每个 10 个故障种子。预期完成 31 个组合和 6,696 条留出记录。
- `replicate` 使用 1957、27183、49331 三套划分。每套均重新生成拟合、评分、校准、测试数据。每个污染情形用 5 个故障种子，一次贪婪路径分别取 $r=3,6,9$。每套预期完成 16 个组合和 3,456 条留出记录。跨划分汇总按划分编号逐行输出。
- `all` 顺序执行 matched、replicate 和 oscillator。每个 Burgers 结果目录有独立协议和逐个实验组合的检查点。中断后，以相同 MATLAB 版本和相同输出根目录执行同一命令即可恢复。原版 `main_full` 归档只用于核对与重建，补实验协议有自己的版本号。

如果 MATLAB 路径上已有旧版同名函数，请确认上面两条 `which` 的首个路径都指向此次解压目录。若当前会话已缓存旧代码，可先关闭并重开 MATLAB，再进入新目录。

## 2. 核验原主实验与重建动力学例图

将原 `main_full.zip` 在自己的目录中解压，把包含 `results.mat` 的目录作为 `mainDir`。

```matlab
mainDir = 'H:\path\to\main_full';  % 改成实际目录
n = CHECK_CSF_MATCHED_ARCHIVE(mainDir,B.matched.outDir);
C = RUN_CSF_BURGERS_PHASE_CASE(mainDir,fullfile(root,'spatial_phase_case'));
```

匹配检查将在原划分中按情形、故障编号、留出轨迹、方法、约化维数对照四个已有方法。完整归档应有 2,976 个重合记录。它同时核对方向选择顺序。动力学例图按预设规则选择空间污染中最终方向集合不同的最小故障种子及第一条留出轨迹。在当前归档中对应种子 2。脚本重建第一 Fourier 模态幅值、相位与相位误差，并先将计算结果与原归档误差核对。若 MATLAB 版本或随机数实现导致归档不一致，改用生成原归档的 MATLAB 环境核对。

## 3. 为什么补这三组实验

### 匹配基线

先用普通评分做预处理 $2\times2$ 对照。四个代码名与拟合及评分数据分别对应。

| 代码名 | 拟合输入 | 评分输入 |
|---|---|---|
| ordinary | 原始 | 原始 |
| fitonly_ordinary | 预处理 | 原始 |
| scoreonly_ordinary | 原始 | 预处理 |
| preclean_ordinary | 预处理 | 预处理 |

另有共享预处理后的固定 POD–Galerkin、固定前 $r$ 个 POD 方向的二次流形、$H=0$ 贪婪、$H=4$ 贪婪和分组评分。两个固定基线直接使用同一 POD 方向并共享投影推进与评估。其耗时只计入实际使用的拟合侧预处理，候选评分次数为零。

稳定 RPCA 对照使用
$$
\min_{L,S}\tfrac12\|D-L-S\|_F^2+\mu_L\|L\|_*+\mu_S\|S\|_1,
\qquad \mu_L=\mu_S\sqrt{\max(n,N)}.
$$
这里 $D$ 是去掉全局中位数后的状态 × 快照矩阵，$N$ 是快照数。$\mu_S=2.5\widehat\sigma$，$\widehat\sigma$ 是逐轨迹时间二阶差分的稳健 MAD 尺度除以 $\sqrt6$，设机器精度量级下限。拟合侧、评分侧分别求解，输出采用 $\widehat L$ 加回中位数。分组预处理与 RPCA 同时更换了罚项结构和输出估计。两者的比较衡量预处理流程差异。参数事先确定，求解信息写入 `rpca_solver.csv`。如果低秩估计的可用秩不足以构造同宽候选池，该拟合被显式记录为失败。参考 Zhou 等, *Stable Principal Component Pursuit*, DOI 10.1109/ISIT.2010.5513535。本工程实现的是使用二次罚项的形式。

### 独立划分与维数

比较共享预处理后的普通 $H=0$、普通 $H=4$ 和分组 $H=4$。同一划分下所有方法共享故障实现和留出初值。相同故障编号在三套划分重复使用，有利于观察对数据划分的敏感性。跨划分结果逐套报告，配对区间在各划分内沿用故障 × 留出轨迹交叉重抽样。每个划分只有一次干净拟合，干净结果作描述性报告。

### 振子理论控制

20 个窗口，突发窗口数从 0 到 20。分别只替换起点或只替换预测目标。等增益组采用解析的精确截尾编码。非等增益组加入已知范数上界的噪声，运行同一分组截尾编码，用可行解的残差作为全局目标差的保守上界，并显式计算分离下界和解析推进 Lipschitz 上界。循环检查实际扰动是否被目标加权界覆盖、加权界是否小于等于原界，以及任何被认证的赢家是否确实保持唯一。等增益、仅污染 8 个目标时，复核 0.670、0.750、0.860 三个归一化数值。

## 4. 结果文件与正文安排

| 位置 | 文件 | 建议报告 |
|---|---|---|
| 第 5 节，理论控制 | oscillator_scan.csv、oscillator_certificate.pdf | 同图展示干净分差、两个界和实际污染后分差。正分差表示保留振荡候选。 |
| 第 6 节，匹配对照 | absolute_metrics.csv、paired_summary.csv | 先给混合及支持重排的四格绝对误差，再给 POD、固定二次流形、贪婪及 RPCA 的配对差。差值为方法减基线。 |
| 第 6 节，跨划分复核 | replication_summary/paired_summary_by_split.csv、replication_summary/selection_agreement_by_split.csv | 按划分与维数报告场误差、相位误差、顺序一致率和最终方向集合一致率。 |
| 第 6 节，机制例图 | spatial_phase_case.csv、spatial_phase_case.pdf | 展示最终方向集有差别的单个归档案例，并交代选择规则。 |
| 补充材料 | selection.csv、selection_pairs.csv、preclean.csv、rpca_solver.csv、computational_cost.csv | 保留每个故障种子、数值失败与求解状态。分别报告预处理和降阶拟合耗时。 |

场误差均值列仅聚合有限值，须和失败数一起读。场误差配对仅使用两边均完成的留出轨迹。相位只在参考振幅达到阈值的时点计算，约化模态缺失的时点保留 $\pi$ 惩罚。振子扫描支持理论条件的解释，Burgers 配对与选基记录给出对应的实证行为。新分支的数值结果应在运行后据实填入文稿。

## 5. 交付时的核验范围

已检查全部 12 个 MATLAB 源文件的结构，并独立复算等增益控制实验的区间和原归档空间污染示例的场误差与相位误差。此环境没有 MATLAB 或 Octave，补实验尚未进行 MATLAB 端到端验证。请以本机 smoke 与主实验归档对照结果判断是否可开始正式运行。
