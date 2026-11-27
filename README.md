# PK–PD 与 DNA damage memory 模型探索

SUM-149PT · Fig. 3 · Python / Jupyter Notebook

## 1. 研究目的

基于 McKenna 等（2017）的多柔比星（DOX）细胞响应研究，首先复现并扩展动态胞内结合药物浓度 $C_B(t)$ 的 PK–PD 模型，再检验损伤记忆、非线性杀伤和细胞周期阻滞能否解释给药后细胞数量的下降与恢复。以下模型是本项目的探索性扩展，并非原论文已验证的 DNA 损伤机制。

## 2. 数据来源

McKenna et al., *Scientific Reports* **7**, 5725 (2017). [DOI: 10.1038/s41598-017-05902-z](https://doi.org/10.1038/s41598-017-05902-z)。使用正文 Fig. 3 的 SUM-149PT 数据及补充材料。184 个观测来自原有 138 个数字化点及高剂量组新增 46 个手动标记点，不是作者逐重复原始计数。时间从给药开始计，洗脱不重置时钟。

| 浓度 (nM) | 6 h | 12 h | 24 h |
|---:|---|---|---|
| 19.53125 | a (12) | b (13) | c (13) |
| 156.25 | d (19) | e (21) | f (23) |
| 1250 | g (30) | h (31) | i (22) |

括号内为观测数。i 组观测截止 509 h；之后的预测属于外推。

- [细胞计数 CSV](https://github.com/RainaYuWang/dox-pkpd/blob/main/fig3/observations.csv)、[手动标记](https://github.com/RainaYuWang/dox-pkpd/blob/main/fig3/manual_points.csv)、[取点核对图](https://github.com/RainaYuWang/dox-pkpd/blob/main/fig3/point_audit.png)
- [CB 输入及说明](https://github.com/RainaYuWang/dox-pkpd/tree/main/reports/fig3_184/cb_input)、[完整拟合参数](https://github.com/RainaYuWang/dox-pkpd/blob/main/reports/fig3_184/full/parameters.csv)、[论文归档](https://github.com/RainaYuWang/dox-pkpd/tree/main/references/papers)

**CB 是模型计算浓度，不是独立测量；X、D、P、A 均为潜在模型状态。**

## 3. 共同 PK 模型

```mermaid
flowchart LR
 CE[Extracellular DOX] -->|kEF VE/VI| CF[Free DOX CF]
 CF -->|kFB| CB[Bound DOX CB]
 CB -->|kBF| CF
 CF -->|kFE| OUT[Efflux]
```

$$\frac{dC_F}{dt}=k_{EF}\frac{V_E}{V_I}C_E-(k_{FE}+k_{FB})C_F+k_{BF}C_B$$

$$\frac{dC_B}{dt}=k_{FB}C_F-k_{BF}C_B$$

```math
C_E(t)=
\begin{cases}
C_{\mathrm{dose}}, & 0 \leq t < T_{\mathrm{wash}} \\
0, & t \geq T_{\mathrm{wash}}
\end{cases}
```

初始 $C_F=C_B=0$。洗脱时胞内状态连续。

| 参数 | 数值 | 单位 | 来源/状态 |
|---|---:|---|---|
| kEF | 3.5e-6 | h⁻¹ | 固定参考校准 |
| kFE | 1.25 | h⁻¹ | 固定参考校准 |
| kFB | 0.21 | h⁻¹ | 固定参考校准 |
| kBF | 0.007155475 | h⁻¹ | 原联合拟合，扩展模型固定 |
| VE | 250 | µL | 胞外体积 |
| VI | 0.004629 | µL | 有效胞内体积，参考校准 |

![九组 CB 时间曲线](assets/notebook_cell_32_1.png)

### 原始九模型筛选

三个 PK 输入：不可逆最终平台、动态零解离、动态可逆结合；三个杀伤函数：线性 $f(z)=\beta z$、Hill n=1、自由 Hill。九种组合使用同一批数据。

| PK | 线性 SSE | Hill n=1 SSE | 自由 Hill SSE |
|---|---:|---:|---:|
| 固定平台 | 8.688146 | 3.656797 | 3.646524 |
| 动态零解离 | 8.894153 | 4.022635 | 3.930409 |
| 动态可逆 | 6.374532 | 1.284926 | **0.629771** |

![九模型拟合](assets/notebook_cell_19_1.png)

## 4. 共同 PD 定义与目标函数

$$H(z;K,n)=\frac{z^n}{K^n+z^n}$$

对于 M0、M1、M2B、H1、H2 和瞬时对照：

$$\frac{dN}{dt}=k_pN(1-N/\theta_s)-k_{kill}(t)N$$

$$SSE=\sum_{s=a}^{i}\sum_j\left[\frac{N_{pred,s}(t_j)-N_{obs,s}(t_j)}{\max_j N_{obs,s}(t_j)}\right]^2$$

各组初始细胞数取首个观测值，九个承载量 $\theta_s$ 分组设置。残差按组最大观测值归一化，不使用置信区间权重。扩展模型固定 PK；原始联合拟合包含 kBF，因此参数计数为 14，固定 PK 后的 M0 条件参数计数为 13。

## 5. M0：直接 Hill 杀伤

```mermaid
flowchart LR
 CB --> H[Hill killing] --> N[Cell population]
 G[Logistic growth] --> N
```

$$k_{kill}=K_{max}H(C_B;K_{half},n)$$

归档参数：$k_p=0.0298797$ h⁻¹，$K_{max}=0.0266041$ h⁻¹，$K_{half}=21.21005$ nM，$n=3.56707$。固定 PK 重建 SSE = 0.62978269，与原九模型拟合 0.629771 存在小的数值求解差异。后续比较采用重建基准。

## 6. M1：单状态损伤记忆

```mermaid
flowchart LR
 CB --> X[Memory X] --> H[Hill killing] --> N[Cell population]
```

$$\dot X=k_{mem}(C_B-X),\quad X(0)=0$$

$$k_{kill}=K_{max}H(X;K_{half},n)$$

X 为浓度等效记忆信号（nM）；$k_{mem}$ 为 h⁻¹，半衰期 $\ln 2/k_{mem}$。联合拟合 SSE = 0.63102584，$k_{mem}=10$ h⁻¹（上界），半衰期约 4.16 min。没有观察到明确拟合改善；快记忆极限接近 M0。

![M1 细胞数拟合](assets/notebook_cell_40_2.png)

![M1 CB 与 X](assets/notebook_cell_40_4.png)

## 7. M2B：直接杀伤 + 线性记忆杀伤

```mermaid
flowchart LR
 CB --> H[Direct Hill]
 CB --> X[Memory X] --> L[Linear killing]
 H --> SUM[Total killing]
 L --> SUM --> N[Cell population]
```

$$\dot X=k_{mem}(C_B-X)$$

$$k_{kill}=K_{max}H(C_B;K_{half},n)+\gamma X/C_{ref}$$

$C_{ref}=21.21005289$ nM 固定，$\gamma$ 为 h⁻¹。$\gamma=0$ 时退化为 M0。联合拟合 SSE = 0.629782667，$\gamma\approx1.10\times10^{-20}$ h⁻¹，几乎为零；此时 $k_{mem}$ 无法由该路径识别。

![M2B 细胞数拟合](assets/notebook_cell_55_1.png)

![M2B 杀伤分解](assets/notebook_cell_55_4.png)

## 8. H1：共享 Hill 系数的双路径模型

```mermaid
flowchart LR
 CB --> H1[Direct Hill n]
 CB --> X[Memory X] --> H2[Memory Hill n]
 H1 --> S[Total killing]
 H2 --> S --> N[Cell population]
```

$$\dot X=k_{mem}(C_B-X)$$

$$k_{kill}=K_{max}H(C_B;K_{half},n)+K_DH(X;EC_{50,D},n)$$

$K_D$ 为最大记忆杀伤速率（h⁻¹），$EC_{50,D}$ 为半最大效应浓度（nM）。两条路径共享可拟合的 n。

## 9. H2：独立 Hill 系数的双路径模型

```mermaid
flowchart LR
 CB --> H1[Direct Hill nC]
 CB --> X[Memory X] --> H2[Memory Hill nD]
 H1 --> S[Total killing]
 H2 --> S --> N[Cell population]
```

$$\dot X=k_{mem}(C_B-X)$$

$$k_{kill}=K_{max}H(C_B;K_{half},n_C)+K_DH(X;EC_{50,D},n_D)$$

H2 比 H1 多一个独立 Hill 系数。联合拟合结果：

| 参数 | H1 | H2 |
|---|---:|---:|
| k_mem (h⁻¹) | 100 | 100 |
| KD (h⁻¹) | 0.010843 | 0.010599 |
| EC50D (nM) | 37.5999 | 37.8185 |
| nD | 8 | 8 |
| SSE | 0.600908335 | 0.600815858 |

两者 k_mem 与 nD 均达到搜索上界，记忆半衰期约 25 秒。H2 的额外参数几乎不改善 SSE。非零 KD 不能证明存在独立的延迟机制。

![H1 H2 细胞数对比](assets/notebook_cell_72_1.png)

![H1 CB 与 X](assets/notebook_cell_72_3.png)

![H2 CB 与 X](assets/notebook_cell_72_4.png)

![H1 杀伤分解](assets/notebook_cell_72_5.png)

![H2 杀伤分解](assets/notebook_cell_72_6.png)

## 10. I-H1 / I-H2：CB 瞬时双 Hill 对照

```mermaid
flowchart LR
 CB --> H1[Direct Hill]
 CB --> H2[Second instantaneous Hill]
 H1 --> S[Total killing]
 H2 --> S --> N[Cell population]
```

I-H1：

$$k_{kill}=K_{max}H(C_B;K_{half},n)+K_DH(C_B;EC_{50,D},n)$$

I-H2：

$$k_{kill}=K_{max}H(C_B;K_{half},n_C)+K_DH(C_B;EC_{50,D},n_D)$$

删除 X 与 k_mem，重新优化参数。若瞬时对照与 H1/H2 拟合相近，则额外 Hill 非线性可能已足以解释改善。独立对照 Notebook 已建立，但上传的综合 Notebook 没有可核实的 I-H1/I-H2 完整拟合结果，因此不填写 SSE，也不展示假设性的拟合曲线。

## 11. M3：细胞周期阻滞、恢复与延迟死亡

```mermaid
flowchart LR
 CB --> D[Damage signal D]
 D -. controls arrest .-> A[Arrested cells A]
 P[Proliferating cells P] -->|a D| A
 A -->|krecover| P
 A -->|kdeath| DEAD[Death]
 CB -. direct Hill killing .-> P
 G[Logistic growth] --> P
```

$$\dot D=k_{mem}(C_B-D)$$

$$a(D)=k_{A,max}H(D;EC_{50,A},n_A)$$

$$\dot P=k_pP\left(1-\frac{P+A}{\theta_s}\right)-K_{max}H(C_B;K_{half},n)P-a(D)P+k_{recover}A$$

$$\dot A=a(D)P-(k_{recover}+k_{death})A$$

$$N_{pred}=P+A,\quad P(0)=N_0,\quad A(0)=D(0)=0$$

Fit A 固定 M0 的生长、直接杀伤和承载量，令 $n_A=n$，拟合五个新增参数：k_mem、kAmax、EC50A、krecover、kdeath。直接杀伤作用于 P；A 不增殖，死亡前计入观测。该观测假设尚需实验核实。D 为浓度等效信号，形成与衰减共用时间尺度，不是独立测得的修复速率。

SSE = 0.617153026，较 M0 降低约 2.01%，但 pseudo-AICc 增加 8.27684。Fit B（共同重拟合 PD 参数）尚未完成。

![M3 细胞数拟合](assets/notebook_cell_98_1.png)

![M3 细胞状态](assets/notebook_cell_99_1.png)

![M3 CB 与损伤信号](assets/notebook_cell_99_2.png)

![M3 阻滞、恢复及死亡通量](assets/notebook_cell_100_1.png)

## 12. 模型比较与结论

| 模型 | 条件参数数 | SSE | pseudo-AICc（已有记录） |
|---|---:|---:|---:|
| M0 | 13 | 0.629783 | -1016.485 |
| M1 | 14 | 0.631026 | — |
| M2B | 15 | 0.629783 | — |
| H1 | 16 | 0.600908 | -1018.004 |
| H2 | 17 | 0.600816 | -1015.603 |
| I-H1 | 15 | 待运行 | — |
| I-H2 | 16 | 待运行 | — |
| M3 Fit A | 18（仅新增 5 个重拟合） | 0.617153 | -1008.208 |

$$\mathrm{pseudo\text{-}AICc}=m\ln(SSE/m)+2q+\frac{2q(q+1)}{m-q-1}$$

m=184，q 为条件模型参数数。该指标基于归一化残差及独立同方差高斯假设，不能视为已建立的真实似然；首点固定、时间相关性、数据读图误差及 M3 未联合重拟合均限制其解释。表中结果为训练误差，无独立验证集。

目前动态 CB 基准能描述部分后期恢复；M1/M2B 未提供明显额外收益；H1/H2 改善约 4.6%，但参数触界，尚不能区分瞬时非线性与损伤记忆；M3 Fit A 的收益不足以抵消其复杂度。下一步建议运行瞬时对照、联合重拟合 M3、进行参数 profile 和按处理条件留出验证，并结合独立 DNA 损伤、细胞周期及死亡测量。

## 13. 复现

原始综合 Notebook：`dox_pkpd_fig3_python(2).ipynb`。建议将各阶段独立 Notebook 分开执行，以避免同名函数覆盖及历史输出混淆。

```bash
python -m pip install numpy pandas scipy matplotlib jupyter
jupyter notebook
```

在各 Notebook 中检查 `REPO_ROOT`、固定版本的 raw GitHub 数据路径与输出目录，再按顺序执行。原始 MATLAB 入口及数据保留在[上游仓库](https://github.com/RainaYuWang/dox-pkpd)。

**图像来源：** 本 README 中的 PNG 直接提取自用户上传综合 Notebook 的保存输出（文件名记录 1-based cell/output 序号）；Mermaid 图为根据实际方程编写的机制示意。未重新运行拟合。综合 Notebook 含历史重复单元及旧输出，本文选取与明确模型定义对应的图像，不将其视为新的独立验证。
