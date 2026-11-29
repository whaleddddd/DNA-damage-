# M0：Carrying capacity 约束与时间初始化分析

SUM-149PT · Doxorubicin PK–PD · Fig. 3

对应 Notebook：`M0_constrained_theta_and_time_initialization.ipynb`

## 1. 研究背景与目的

原有 dynamic CB + free Hill 模型允许九个 treatment conditions 分别拟合 carrying capacity（θ）。虽然拟合误差较低，但高剂量组的 θ 明显低于 control 参考值，可能吸收了未显式描述的药物效应。

本阶段不引入 DNA damage 参数，而是检验：限制 θ 后拟合能力损失多少？是否需要 treatment-specific θ？时间初始化是否影响结论？最终为 damage memory 模型建立具有生物学约束的 baseline。

## 2. 数据与来源

- [McKenna et al. (2017), Scientific Reports](https://doi.org/10.1038/s41598-017-05902-z)，正文 Fig. 3 及 Supplement pp. 3–4。
- [上游项目 dox-pkpd](https://github.com/RainaYuWang/dox-pkpd)。Notebook 默认读取固定 commit `0faa602ff20831d96750bc1a8725cd8f2e1cfc25`。
- [fig3/observations.csv](https://github.com/RainaYuWang/dox-pkpd/blob/0faa602ff20831d96750bc1a8725cd8f2e1cfc25/fig3/observations.csv)：184 个数字化细胞计数观测。
- [固定 PK 参数](https://github.com/RainaYuWang/dox-pkpd/blob/0faa602ff20831d96750bc1a8725cd8f2e1cfc25/reports/model_d_fixed_parameters.csv) 与 [原拟合参数](https://github.com/RainaYuWang/dox-pkpd/blob/0faa602ff20831d96750bc1a8725cd8f2e1cfc25/reports/fig3_184/full/parameters.csv)。

| Dose (nM) | 6 h | 12 h | 24 h |
|---:|---|---|---|
|19.53125|a|b|c|
|156.25|d|e|f|
|1250|g|h|i|

数据为数字化观测而非原始重复实验数据；CB 为 PK 模型预测值。control θ = 35143.62 来自先前项目参考，尚需核实与 Fig. 3 control 的一致性。

## 3. 共同 PK–PD 方程

```mermaid
flowchart LR
 CE[Extracellular DOX] --> CF[Free DOX]
 CF -->|kFB| CB[Bound DOX]
 CB -->|kBF| CF
 CF -->|kFE| OUT[Efflux]
 CB --> H[Free Hill killing]
 H --> N[Cell count]
 T[Carrying capacity] --> N
```

```math
\frac{dC_F}{dt}=k_{EF}\frac{V_E}{V_I}C_E-(k_{FE}+k_{FB})C_F+k_{BF}C_B
```

```math
\frac{dC_B}{dt}=k_{FB}C_F-k_{BF}C_B
```

```math
C_E(t)=\begin{cases}
C_{\mathrm{dose}}, & 0\leq t<T_{\mathrm{wash}} \\
0, & t\geq T_{\mathrm{wash}}
\end{cases}
```

```math
k_{\mathrm{kill}}(t)=K_{\max}\frac{C_B(t)^n}{K_{\mathrm{half}}^n+C_B(t)^n}
```

```math
\frac{dN_j}{dt}=k_pN_j\left(1-\frac{N_j}{\theta_j}\right)-k_{\mathrm{kill}}(t)N_j
```

PK 参数（包括 kBF）固定，四个共享 PD 参数 kp、Kmax、Khalf、n 在每种设置中重新优化。因此本分析属于 conditional PD analysis。

## 4. 四种 θ 约束

```math
\theta_{\mathrm{control}}=35143.62,\qquad 0.7\theta_{\mathrm{control}}\leq\theta\leq1.3\theta_{\mathrm{control}}
```

| 模型 | θ 设置 | PD 自由参数 |
|---|---|---:|
| M0-A | 九个独立 θ，范围 100–100000000 | 13 |
| M0-B | 九个独立 θ，范围 24600.534–45686.706 | 13 |
| M0-C | 一个共享 θ，同上约束 | 5 |
| M0-D | 固定 θ = 35143.62 | 4 |

## 5. 两种时间初始化

```mermaid
flowchart TD
 PK[PK starts at dosing 0 h] --> T0[T0: first recorded count assigned to 0 h]
 PK --> T1[T1: first observation strictly after washout]
 T0 --> A[Fit A B C D]
 T1 --> B[Fit A B C D]
 A --> C[Compare common observation window]
 B --> C
```

T0 保留原项目初始化假设；T1 在严格晚于 washout 的首个观测点初始化 N，且该锚点不计入残差。两者的 CF、CB 均从给药 0 h 开始计算，不在 T1 重置。共同评分窗口严格晚于 T1 锚点。CSV 时间假定为给药后时间，仍需核实实验定义。

## 6. 数值方法与评分

PK 使用分段矩阵指数求解；PD 使用 logistic 方程的积分形式，时间网格 0.5 h，并纳入观测时间及 washout。使用 log-space bounded least squares、多起点优化（6 个随机起点，另有基准及嵌套模型起点），随机种子 2026。

```math
r_{ij}=\frac{N_{\mathrm{pred},j}(t_i)-N_{\mathrm{obs},j}(t_i)}{\max_i N_{\mathrm{obs},j}(t_i)},\qquad SSE=\sum_{ij}r_{ij}^2
```

```math
\mathrm{pseudo\text{-}AICc}=m\ln(SSE/m)+2q+\frac{2q(q+1)}{m-q-1}
```

m 为残差数量，q 为 PD 自由参数数加一个残差方差参数。AICc 仅在同一时钟内比较；跨时钟比较 common_SSE。共同窗口仍为样本内诊断，并非独立验证。

## 7. 实际拟合结果

以下数值来自用户运行 Notebook 后提供的结果截图，未重新运行拟合。

| Clock | Model | SSE | Common SSE | pseudo-AICc | ΔAICc |
|---|---|---:|---:|---:|---:|---:|
| T0 | A | 0.629783 | 0.530699 | -1014.140983 | 0 |
| T0 | B | 2.344376 | 2.189710 | -772.291414 | 241.849569 |
| T0 | C | 5.753452 | 5.678561 | -625.110403 | 389.030580 |
| T0 | D | 5.825841 | 5.732045 | -624.947271 | 389.193712 |
| T1 | A | 0.532307 | 0.532307 | -915.719154 | 0 |
| T1 | B | 2.440156 | 2.440156 | -664.490770 | 251.228384 |
| T1 | C | 6.289110 | 6.289110 | -526.544140 | 389.175014 |
| T1 | D | 6.308523 | 6.308523 | -528.189881 | 387.529273 |

![模型比较实际输出](assets/model_comparison.png)

T0-D 的 SSE 是 T0-A 的约 9.25 倍，说明原模型高度依赖独立 θ。T0-C 相对 T0-D 仅降低约 1.24% SSE；T1 下仅降低约 0.31%。A 在两种时钟下均为当前统计拟合最优模型，D 并非统计最优，而是用于检验损伤机制的约束基准。

## 8. θ 拟合结果

![各组实际 theta 输出](assets/theta_results.png)

| Panel | T0-A | T0-B | T1-A | T1-B |
|---|---:|---:|---:|---:|
|a|34997.88|40379.16|34357.07|39426.15|
|b|33312.91|43998.07|32974.04|43434.98|
|c|30428.10|45686.71|29754.15|45686.71|
|d|23377.15|38181.96|23566.23|38519.48|
|e|25192.27|44042.66|25213.41|44854.21|
|f|28544.26|45686.71|28205.80|45686.71|
|g|22875.36|41076.77|22653.73|41332.12|
|h|9324.90|24600.53|9199.16|24600.53|
|i|6540.32|45686.71|6698.79|24600.53|

| 模型 | T0 | T1 |
|---|---:|---:|
| C (shared fitted) | 30627.52 | 31261.62 |
| D (fixed control) | 35143.62 | 35143.62 |

A 中 h、i 的 θ 明显偏低；B 多个参数触界，尤其 i 随初始化从上界变为下界，提示参数代偿、可辨识性或局部最优问题，不能据此断言真实 carrying capacity 改变。

## 9. 分阶段残差

![阶段残差实际输出](assets/phase_residuals.png)

阶段以 washout 为参考：early ≤72 h，middle >72 至 240 h，late >240 h。残差为预测减观测后归一化。负 bias 表示低估细胞数。

T1-D 的 h late SSE = 1.823172、bias = -0.186683；i middle SSE = 1.491958、bias = -0.460434。T0-D 的 h late SSE = 1.444279、bias = 0.019311，说明均值接近零也可能掩盖较大时间变化误差。后续应检查逐点残差与拟合曲线，不能直接把所有误差归因于额外杀伤。

## 10. 下一阶段 baseline 决策

暂定 T0-D，固定 θ = 35143.62 cells，SSE = 5.825841。保留 T1-D 作为初始化敏感性分析，C 作为 θ 敏感性分析，A 作为原始拟合能力参考。若实验时间定义要求 T1，应优先遵循实验设计。

下一步拟议模型（尚未在本 Notebook 中实现）：

```math
\frac{dX}{dt}=k_{\mathrm{repair}}(C_B-X)
```

```math
k_{p,\mathrm{eff}}=k_p\left(1-I_{\max}\frac{X}{EC_{50,D}+X}\right)
```

```math
\frac{dN}{dt}=k_{p,\mathrm{eff}}N\left(1-\frac{N}{35143.62}\right)-k_{\mathrm{kill}}(t)N
```

重新优化直接杀伤及增殖参数，比较瞬时 X=CB 对照，检验真正的时间记忆是否有额外贡献。X 是潜在浓度等效损伤信号，不是实测 DNA damage。还需核实 control、检查 kBF 与 repair rate 的代偿、参数 profile、网格收敛及留一条件预测。

## 11. 运行方法

```bash
python -m pip install numpy pandas scipy matplotlib jupyter
jupyter notebook M0_constrained_theta_and_time_initialization.ipynb
```

默认 `REPO_ROOT = None` 从 GitHub 固定版本读取 CSV；离线运行时将 `REPO_ROOT` 设置为本地仓库路径（建议同一 commit）。执行 Run All Cells。输出写入当前工作目录的 `m0_constrained_output/`，不会修改上游源代码。

| 输出文件 | 内容 |
|---|---|
| T0_fits.png / T1_fits.png | 九宫格细胞数量拟合 |
| T0_residuals.png / T1_residuals.png | 共同窗口残差图 |
| summary.csv | SSE、common SSE、pseudo-AICc |
| panel.csv | 每组 θ 与共同窗口 SSE |
| parameters.csv | 参数估计及边界检查 |
| residuals.csv | 共同窗口逐点残差 |
| phase.csv | 分阶段 SSE、bias、n |
| optimizer.csv | 多起点收敛记录 |

本 README 的三张图片为用户提供的实际运行截图；未取得此次运行生成的四张拟合及残差 PNG，因此未将其作为已存在的图片引用。
