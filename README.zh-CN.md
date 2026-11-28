# Douglas–Rachford 分裂末次影子目标差的精确界与反例

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24632906.svg)](https://doi.org/10.5281/zenodo.24632906)
[![Verify Exact Certificates & Lean Kernel](https://github.com/XiaTiaoQAQ/drs-last-shadow-bounds/actions/workflows/verify.yml/badge.svg)](https://github.com/XiaTiaoQAQ/drs-last-shadow-bounds/actions/workflows/verify.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**完整解决 Abbaszadehpeivasti 与 Zamani ([arXiv:2509.06676v2](https://arxiv.org/abs/2509.06676v2)) 第 5 节的猜想 5.1、5.6 与 5.7**

**作者：** 王逸凡（YiFan Wang，[`@XiaTiaoQAQ`](https://github.com/XiaTiaoQAQ)）· `wangyifan@404.fan`  
**Zenodo 永久归档：** v1.0.0 [`10.5281/zenodo.24632906`](https://doi.org/10.5281/zenodo.24632906) · 全版本 Concept DOI [`10.5281/zenodo.24632905`](https://doi.org/10.5281/zenodo.24632905)  
**论文稿件：** [paper/extensions.pdf](paper/extensions.pdf)（[LaTeX 源码](paper/extensions.tex)）  
**前序工作：** [`XiaTiaoQAQ/silver-drs-counterexample`](https://github.com/XiaTiaoQAQ/silver-drs-counterexample)（Zenodo v1.0.0 [`10.5281/zenodo.24619665`](https://doi.org/10.5281/zenodo.24619665)，v1.1.0 [`10.5281/zenodo.24621076`](https://doi.org/10.5281/zenodo.24621076)）

[English Version (README.md)](README.md)

---

## 核心结论总览

Abbaszadehpeivasti 与 Zamani 在 [arXiv:2509.06676v2](https://arxiv.org/abs/2509.06676v2) 第 5 节中提出了关于 Douglas–Rachford 分裂算法（DRS）末次影子点复合目标差 $F(y^N) - \min F$（$F = f + g$）的三个公开猜想（Assumption 5：$f$ 凸且 $L$-光滑，$g$ 闭真凸，步长 $\gamma > 0$，初始距离 $\|w^1 - w^\star\|$）。

本仓库对这三个猜想给出了**完整且经机器精确核验的解答**。所有有限代数证书均可通过零第三方依赖的 Python 标准库脚本（`python3 -B -S verify.py`）重放，关键结论同步附带仅依赖标准库的 Lean 4.14.0 内核审验文件（`lean --trust=0`，零 `sorry`、零自定义公理）：

| 猜想 | 对应算法 | 结论 | 核心定量结果 | 主要验证代码与内核文件 |
| :--- | :--- | :--- | :--- | :--- |
| **猜想 5.1** | 常松弛 DRS（Algorithm 2） | **完整证明成立且紧** | 对任意有限维空间、任意 $N \ge 1$、全部 $0 < \lambda \le \frac{1+\sqrt{5}}{2}$ 及 $0 < \gamma L \le 2\sqrt{2}-1$（含两上端点）均严格成立且界可达到 | `constant_complete.py`、`constant_physical.py`、`constant_range.py`、`constant_two.py`、`constant_finite_range.py` |
| **猜想 5.6** | 银步长 DRS（Algorithm 2） | **对任意正参数普适失效** | 对**每个**容许的 $C = \gamma L > 0$，均存在单个固定的有限维处处有限凸函数对，使得 $\lim_{k\to\infty}[F(y^{2^k}) - \min F] = +\infty$（直接构造验证至 $C = 1/100$，超越猜想界 $>1.16\times 10^9$ 倍） | `family.py`、`independent_family.py`、`construction.py`、`direct.py`、`lean/Universal.lean` |
| **猜想 5.6**（精确临界轮数） | 银步长 DRS（Algorithm 2） | **精确临界二幂为 $N = 128$** | $N \in \{2,4,8,16,32,64\}$ 在全参数区间上严格成立且紧；**首次失效发生在 $N = 128$**，可在 10 维（$\gamma L = 457/250$，$1.0059\times$）与 36 维（$\gamma L = 9/5$，$1.1076\times$）实现 | `compact_horizon.py`、`finite.py`、`lean/Horizon128.lean`、`prior/` |
| **猜想 5.6**（固定低维失稳） | 银步长 DRS（Algorithm 2） | **固定 12 维周期非最优与发散** | 单个固定的 12 维处处有限函数对（$\gamma L = 457/250$）：每 128 步精确回到同一非最优点 $y_e$（$F(y_e) - \min F = 496153852377 / 5\times 10^{21}$，自 $2^{25}$ 起所有二幂轮数均失效），且 $F(y^{2^k+1}) \to +\infty$；固定 230 维对实现 $F(y^{2^k}) \to +\infty$ | `fixed_twelve.py`、`independent_twelve.py`、`colored_ring.py`、`bounded_orbit.py`、`lean/FixedTwelve.lean`、`lean/TwelveSupports.lean` |
| **猜想 5.7** | 动量加速 DRS（Algorithm 3） | **二维显式反例证伪** | 闭式平面函数对（$\gamma = L = 1, \lambda = 1/64, u^1 = w^1 = (1,0), N = 1600$）：处处有限二次函数 $g(z) = \frac{63}{2}z_2^2$ 超越界 **$2.00313$ 倍**，直线示性函数 $g = \iota_{\{z_2=0\}}$ 超越界 **$2.19214$ 倍** | `momentum_witness.py`、`momentum_intervals.py`、`lean/Momentum.lean` |

---

## 结果图示

### 1. 猜想 5.6 的精确临界二幂轮数（$N = 64$ vs. $N = 128$）与固定 12 维失稳机制

![猜想 5.6 的精确临界轮数与固定 12 维失稳行为](figures/silver_critical_horizon_and_12d.png)

* **(a)** 通用对偶证书覆盖 $N \le 64$ 的全参数区间 $(0, 2\sqrt{2}-1]$ 并证明其紧性；而在 $N = 128$ 处即出现单位初始半径反例，包括 36 维（$\gamma L = 9/5$，比值 $1.1076\times$）与 10 维（$\gamma L = 457/250$，比值 $1.0059\times$）构造。
* **(b)** 在固定 12 维处处有限凸函数对（$\gamma L = 457/250$）上，首步银步长 $h_1 = \sqrt{2}$ 借助轴向二次铰链吸收了任意长的桥接溢出。所有二幂时刻 $y^{2^k}$（$k \ge 7$）周期性地回到同一非最优点 $y_e$，于 $k = 25$ 首次超越猜想界（$1.4726\times$）并在所有 $k \ge 25$ 持续失效；与此同时，桥接后一步的影子目标差 $F(y^{2^k+1})$ 按 $\Theta(\rho^{2k})$ 逃逸至 $+\infty$，印证了有界轨道定理所刻画的结构必然性。

### 2. 猜想 5.7 的二维平面反例（动量加速 DRS，Algorithm 3）

![猜想 5.7 的二维平面反例与比值演化](figures/conjecture_5_7_planar.png)

* 取 $\gamma = L = 1$、$\lambda = 1/64$、$u^1 = w^1 = (1,0)$，构造分段二次光滑函数与次项：
  $$f(z) = \frac{(\max\{3z_1+4z_2, 0\})^2 / 15 + (\min\{3z_1+4z_2, 0\})^2}{50}, \qquad g(z) = \frac{63}{2}z_2^2 \text{（或 } \iota_{\{z_2=0\}}\text{）}。$$
  横跨曲率接缝 $3z_1 + 4z_2 = 0$ 的非对称 Hessian 放大了 Nesterov 动量振荡，使比值 $R_g(k) = F(y^k) / [2/((k^2+7k-8)\lambda + 8)]$ 在 $k = 1371$ 处首次超过 $1$，并于 $N = 1600$ 达到 **$2.00313181\times$**（处处有限二次 $g$）与 **$2.19213505\times$**（直线示性函数 $g$）。

### 3. 猜想 5.1 全参数证明图谱与第 5 节三大猜想综合对比

![猜想 5.1 全参数证明图谱与三大猜想汇总](figures/section5_resolution_atlas.png)

* **(a)** 猜想 5.1 全参数矩形 $(0, (1+\sqrt{5})/2] \times (0, 2\sqrt{2}-1]$ 的精确无遗漏覆盖：总松弛较短区（$h = (N-1)\lambda \le 3/5$ 解析证明）、物理时间标度区（$\lambda \le 1/8$，5 段张量 Bernstein 切片）以及中大松弛区（$\lambda \in [1/8, 1/4] \cup [1/4, (1+\sqrt{5})/2]$，含 $N=2$ 黄金数域隔离、$3 \le N \le 22$ 的 127 个三次 Bernstein 单元及 $N \ge 23$ 的 $2\times 210$ 瞬态与半直线证书）。
* **(b)** 三个猜想的精确认证比值汇总，跨越猜想 5.1 的严格紧界（$1.00\times$）直至猜想 5.6 在 $\gamma L = 1/100$ 处超越上界 $>1.16\times 10^9$ 倍的直接构造。

---

## 可复现验证方式

### 1. Python 标准库完整重放（零第三方依赖）

一键核验全部 46 份 JSON 证书、SHA-256 校验和、精确有理数与二次域算术、无分数 Bareiss Schur 主元以及张量 Bernstein 正定性证书：

```bash
python3 -B -S verify.py
```

独立交叉复现与任意正参数 $C = \gamma L$ 构造测试：

```bash
python3 -B -S independent_family.py
python3 -B -S independent_twelve.py
python3 -B -S construction.py 1/100000000
```

### 2. Lean 4.14.0 独立内核审验（仅依赖标准库，零自定义公理）

[`lean/`](lean/) 目录下全部 5 份 Lean 文件仅依赖 Lean 4.14.0 标准库（零 `sorry`、零 `admit`、零自定义 `axiom`、零 `native_decide`）：

```bash
# 一键核验 Lean 源码与 JSON 证书字面量一致性并运行全部 5 份内核文件（23 个零公理声明）
python3 -B -S lean/audit.py --lean lean

# 或逐一执行：
lean --trust=0 lean/Universal.lean
lean --trust=0 lean/Horizon128.lean
lean --trust=0 lean/FixedTwelve.lean
lean --trust=0 -s 131072 lean/TwelveSupports.lean
lean --trust=0 -s 262144 lean/Momentum.lean
```

### 3. 重新生成论文配图与编译 PDF

```bash
# 重新生成三组 300 DPI PNG 与矢量 PDF 配图
uv run --with matplotlib --with numpy python3 scripts/generate_figures.py

# 编译论文 PDF
tectonic -X compile paper/extensions.tex
```

---

## 信任边界说明

所有有限代数断言（凸插值支撑不等式、近端算子包含关系、精确有理数/二次域迭代轨迹、无分数 Bareiss Schur 补正定性及张量 Bernstein 控制矩阵正定性）均通过零第三方依赖的 Python 标准库代码与独立的 Lean 4.14.0 内核文件进行机械化核验；Moreau 包络插值引理、可数上确界的局部有限性、全局光滑常数界以及无穷步长望远镜求和论证已在论文 [`paper/extensions.pdf`](paper/extensions.pdf) 中给出完整数学证明。

---

## 引用格式

```bibtex
@software{wang2026drslastshadow,
  author       = {Wang, YiFan},
  title        = {Sharp Bounds and Counterexamples for the Last Douglas--Rachford Shadow},
  year         = {2026},
  month        = nov,
  version      = {v1.0.0},
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.24632906},
  url          = {https://doi.org/10.5281/zenodo.24632906}
}
```

结构化引用信息见 [`CITATION.cff`](CITATION.cff)。

---

## 致谢

本研究使用了 AI 工具辅助探索与验证。
