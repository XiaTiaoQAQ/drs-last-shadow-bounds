# 文献核查

核查日期为 2026 年 11 月 28 日。按 arXiv 编号、作者、猜想编号、银步长、末次目标差、固定维数失稳、小参数和 128 次查询的组合检索公开网页、arXiv 及公开代码库，并阅读下列一手材料。在这次检索范围内，没有找到已给出「每个正参数均失效」「首次可能失效的二幂为 128」或「同一有限维函数对上二幂目标差趋于无穷」的其他公开证明。这个记录描述可检索文献的覆盖范围，不能排除尚未收录的成果。

| 一手材料 | 与本次结论的关系 |
|---|---|
| Abbaszadehpeivasti、Zamani，v2 第 5 节 | 核对 Assumption 5、Algorithm 2 的近端次序、5.6 的开区间与终点、Algorithm 3 的初始化及动量。5.6 的末次松弛不影响输出。[原文](https://arxiv.org/html/2509.06676v2#S5) |
| Wang，2026 年 11 月 28 日，v1.0.0 | 已有三份反例、短轮数对偶证书、保守残差和二次首项正面结果。已逐一重放三份反例。本目录复用了其中 $N\le64$ 的已证上界。[代码与论文](https://github.com/XiaTiaoQAQ/silver-drs-counterexample/tree/6d891b9e39992a25802a98fa6d24467f33f1c833) |
| Wang，同日 v1.1.0 | 在本次探索期间发布。GitHub 和 Zenodo 的官方 API 均已回查。新增端到端 Lean 证明。其发散定理在第 $m$ 项使用对应的空间、函数与轨迹，短轮数证书与 v1.0.0 相同。本次定理先固定空间、函数与起点，再令 $N$ 趋于无穷。[正式版本](https://doi.org/10.5281/zenodo.24621076) · [发散定理源码](https://github.com/XiaTiaoQAQ/silver-drs-counterexample/blob/f98e453880b5e2ef44d0e482259b5e2d398f6dc1/EndToEndCounterexample.lean#L154-L160) |
| Pitchford 的 DRS 残差反例 | 明确针对原文 3.5 的残差性能指标，单列了第 5 节的目标差问题。[作者的证书仓库](https://github.com/ipitchford/douglas-rachford-residual-counterexamples) |
| Patrinos、Stella、Bemporad | 通过 Douglas–Rachford envelope 研究加速方法。凸二次首项的结果、不同的动量规则和本工作的一般非线性首项需区分。[论文](https://arxiv.org/abs/1407.6723) |
| Bok、Altschuler | 从光滑优化到复合优化的归约，以及近端梯度的步长加速。其查询规则与这里的两个反射近端查询不同。[论文](https://arxiv.org/abs/2506.23756) |
| Santamaria | 扩展 DRS 在可变松弛下的收敛范围与末次残差。适用松弛条件和性能指标与本次银步长目标差不同。[论文](https://arxiv.org/abs/2611.29137) |
| Zamani、Abbaszadehpeivasti、de Klerk | 给出强凸条件下 ADMM 的精确对偶目标上界。把该上界转用于这里的第二近端影子需要保持迭代次序与初始化。[正式论文](https://doi.org/10.1007/s10107-023-02037-0) |
| Taylor、Hendrickx、Glineur | 精确复合凸插值与性能估计方法的基础文献。[论文](https://arxiv.org/abs/1512.07516) |

检索式包括 `"Conjecture 5.6" Douglas silver counterexample`、`"silver-relaxed" Douglas fixed dimension divergent last-shadow`、`2509.06676 accelerated conjecture 5.7 composite objective`、`Douglas Rachford 128 small proximal parameters` 及常松弛末次目标差相关变体。对同名率界优先核对函数类、操作次序、参数、输出和初始半径。

对 5.7 的二维反例再次检索了原文编号、作者名和 `"Conjecture 5.7" "Douglas" counterexample`、`accelerated Douglas Rachford small relaxation nonlinear counterexample` 等组合。没有检得以相同初始化、动量及末次复合目标给出这项反例的公开文献。Patrinos 等的加速结果考虑凸二次首项。本例在两侧使用不同曲率。近期精确 FISTA 结果使用近端梯度迭代；本例每次查询依次计算两个近端算子。另核对了讨论经典分裂复杂度的 Davis–Yin 论文。[原文 5.7](https://arxiv.org/html/2509.06676v2#S5.SS2) · [Patrinos 等](https://arxiv.org/abs/1407.6723) · [FISTA 分析](https://arxiv.org/html/2609.35762v1#S5) · [Davis–Yin](https://arxiv.org/abs/1406.4834)

进一步核对常松弛 5.1 的小参数全轮数结论。Wang、Ma、Yang、Zhou 的常松弛近端点定理涉及单个近端算子；两项 DRS 的任意首项不能由该定理直接代换。arXiv:2506.23475 的 DRS 第 3 节证明了平均点的原始−对偶间隙率。在此次检索范围内，未检得相同的两项近端次序、末次复合目标和单位半径锐常数对一般函数的这一全轮数结论。[常松弛近端点定理](https://arxiv.org/html/2410.08890#S3) · [DRS 平均点分析](https://arxiv.org/html/2506.23475#S3) · [原猜想](https://arxiv.org/html/2509.06676v2#S5)

另对 $2C\le\lambda$ 的全轮数区域及低维固定函数检索了 Chambolle–Pock、ADMM、松弛 Peaceman–Rachford 与近端点法的末次锐界。Bousselmi、Hendrickx、Glineur 证明了 Chambolle–Pock 的原始−对偶间隙界并数值研究末次原始误差。Chikhi 的结果适用于一个凸函数的松弛近端点及其 Moreau 包络。Davis、Yin 分析了光滑性、强凸性和线性正则性等条件下的分裂算法。此次查询未定位到与上述一般函数常松弛参数区域、归一化半径和末次复合目标相同的公开锐界，亦未定位到文中固定 363 维发散例。[Chambolle–Pock 性能估计](https://arxiv.org/abs/2302.08781) · [松弛近端点的末次表现](https://arxiv.org/abs/2609.13765) · [Davis–Yin 正则性分析](https://arxiv.org/abs/1407.5210)

在归档 5.1 全参数证明前，再次按作者、编号、黄金比松弛区间、末次第二近端点与 $1/[4\gamma(1+(N-1)\lambda)]$ 的组合检索。原文将 5.1 列为猜想，并在同节讨论 ADMM 的相关界。对照首项和次项的近端次序、目标变量及初始距离后，在此次可检索资料中未发现相同的通用定理。Giselsson–Boyd 的全局线性率使用不同的正则性假设。Santamaria 的结果给出末次残差界。检索结论限于以上日期与来源。[原文第 5 节](https://arxiv.org/html/2509.06676v2#S5) · [ADMM 对偶目标界](https://doi.org/10.1007/s10107-023-02037-0) · [全局线性率](https://link.springer.com/article/10.1007/s11784-017-0417-1) · [可变松弛残差](https://arxiv.org/abs/2611.29137)

对有界轨迹判据，另检索了银步长、二幂时刻前后输入、有界性以及末次原始目标的小 $o$ 速率。Davis–Yin 提供了比较分裂残差与目标误差的一般不等式。本文将光滑次梯度估计与银步长的无界桥接及有限维紧性结合，得到沿任一有界桥接子序列的结论。此次检索未定位到该银步长表述。[Davis–Yin](https://arxiv.org/abs/1406.4834) · [原猜想](https://arxiv.org/html/2509.06676v2#S5)


在归档固定 12 维反例之前，另按原文编号、`Douglas–Rachford silver stepsize cycling shadow`、`fixed low-dimensional convex pair silver relaxation`、`nonoptimal periodic shadow unbounded relaxation` 及近端点复合优化变体查找。Altschuler–Parrilo 的银步长用于光滑梯度法，Bok–Altschuler 处理近端梯度等归约，Santamaria 的收敛条件限制松弛序列。本次在已检索的公开来源中未找到同一凸函数对上每 128 次查询精确回到非最优影子，并在无界银步长之后出现无界目标值的先例。[银步长梯度法](https://link.springer.com/article/10.1007/s10107-024-02164-2) · [复合优化归约](https://link.springer.com/article/10.1007/s10107-026-02377-7) · [可变松弛 DRS](https://arxiv.org/abs/2611.29137) · [原文第 5 节](https://arxiv.org/html/2509.06676v2#S5)
