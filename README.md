# The moving-trap conjecture for two-species annihilation

Zirun Nie · Qiuzhen College, Tsinghua University · Version 2.0, 27 December 2026

[Paper](paper.pdf) · [Source](paper.tex) · [Checksums](SHA256SUMS) · [First edition](https://github.com/GhoulRabbit/annihilation-moving-trap-conjecture/tree/v1.0)

For two-species annihilation the moving-trap conjecture holds in dimensions d ≥ 2 and fails on the line. We find the exact small-bias coefficient via a two-phase heat equation.

The [original conjecture](https://arxiv.org/pdf/1010.3958v4#page=4) asks for the constant beyond the logarithmic orders proved by Bramson and Lebowitz. A stopping estimate controls the cost of counting majority walkers which would have reached the tagged path after their death. In dimension one a change of the initial intensities improves strictly on the trap prediction.

## The one-dimensional coefficient

Version 2 identifies the cost of observing a single surviving minority particle as the initial bias tends to zero after the time limit. For independent Poisson counts and for an initial choice of one particle per site, the coefficient is the minimum quadratic cost of an initial perturbation for a two-phase heat equation, divided by the limiting initial charge variance. A final-window estimate detects individual survivors even when their empirical mass vanishes in the limit.

The [interval certificate](cost.py) bounds the variational upper estimate at a two-to-one ratio of Poisson intensities. Its [output](cost.txt) bounds the integral, giving an upper bound on the decay cost.

## Verification

Compile paper.tex with XeLaTeX until the references stabilize. The fonts are Times New Roman and TeX Gyre Termes Math. The paper gives mathematical proofs. This version does not include a Lean formalization.

Run `python checks.py --verify` with assertions enabled. The [checks](checks.py) cover 46,404 elementary discrepancy transitions, 384 stopping problems, the small-bias coefficient in a discrete heat model, algebraic inequalities and six evaluations of the one-dimensional cost. See the [scope and commands](VERIFICATION.md) and [results](results.json).

## Problem and version links

[Drewitz, Gärtner, Ramírez and Sun, Section 1.3.3](https://arxiv.org/pdf/1010.3958v4#page=4) · [Paper page](https://ghoulrabbit.github.io/annihilation-moving-trap-conjecture/) · [Version 2.0](https://github.com/GhoulRabbit/annihilation-moving-trap-conjecture/tree/v2.0) · [Citation](CITATION.cff)

Does the minority density decay at the logarithmic rate of survival among Poisson traps at the excess density? Write δ for the initial density gap and b for the majority jump rate. In the plane the negative logarithm of minority density is asymptotic to π b δ t/log t. Above dimension two its linear rate is the annealed exponent of the moving-trap model. On the line, at a two-to-one ratio of Poisson intensities, the limit superior of the ratio to the prediction is less than 0.3770618. Near balance we give the variational constant multiplying δ²√t, with time sent to infinity first. At common jump rate a and limiting initial charge variance σ², this constant is √(πa)/σ². The walks can have distinct positive jump rates and the reaction rate can be finite and positive or infinite.

两种粒子在格点上随机游走，相遇时成对湮灭。初始密度差为 δ，多数粒子的跳率为 b。二维时，少数粒子密度的负对数渐近于 πbδt/log t。三维起，线性衰减率由密度 δ 的移动陷阱模型给出。一维中，每对不等的正泊松强度都使原预测失效，初始强度二比一时对数衰减代价的上极限小于预测的 0.3770618 倍。 一维近临界的精确系数由两相热方程的变分问题给出。同速 a 时，令 σ² 为初始净粒子数的极限方差，先令时间趋于无穷再让密度差趋于零，δ²√t 的系数为 √(πa)/σ²。

Zirun Nie. The moving-trap conjecture for two-species annihilation. Preprint, version 2.0, 27 December 2026. https://github.com/GhoulRabbit/annihilation-moving-trap-conjecture/tree/v2.0
