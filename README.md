# The moving-trap conjecture for two-species annihilation

Zirun Nie · Qiuzhen College, Tsinghua University · Version 1.0, 27 December 2026

[Paper](paper.pdf) · [Source](paper.tex) · [Checksums](SHA256SUMS)

For two-species annihilation at unequal initial densities, the moving-trap conjecture of Drewitz, Gärtner, Ramírez and Sun holds in dimensions d ≥ 2 and fails on the line at every positive unequal pair of Poisson intensities.

The [original conjecture](https://arxiv.org/pdf/1010.3958v4#page=4) asks for the constant beyond the logarithmic orders proved by Bramson and Lebowitz. A stopping estimate controls the cost of counting majority walkers which would have reached the tagged path after their death. In dimension one a change of the initial intensities improves strictly on the trap prediction.

## Verification

Compile paper.tex with XeLaTeX until the references stabilize. The fonts are Times New Roman and TeX Gyre Termes Math. The paper gives mathematical proofs. This version does not include a Lean formalization.

The [checks](checks.py) cover 46,404 elementary discrepancy transitions, 384 stopping problems, algebraic inequalities and six evaluations of the one-dimensional cost. See the [scope and commands](VERIFICATION.md) and [results](results.json).

## Problem and version links

[Drewitz, Gärtner, Ramírez and Sun, Section 1.3.3](https://arxiv.org/pdf/1010.3958v4#page=4) · [Paper page](https://ghoulrabbit.github.io/annihilation-moving-trap-conjecture/) · [Version 1.0](https://github.com/GhoulRabbit/annihilation-moving-trap-conjecture/tree/v1.0) · [Citation](CITATION.cff)

Does the minority density decay at the logarithmic rate of survival among Poisson traps at the excess density? Write δ for the initial density gap and b for the majority jump rate. In the plane the negative logarithm of minority density is asymptotic to π b δ t/log t. Above dimension two its linear rate is the annealed exponent of the moving-trap model. On the line, at a two-to-one ratio of Poisson intensities, the limiting upper ratio to the prediction is at most 9 − 6√2. Near balance the one-dimensional logarithmic cost has order δ²√t, with time sent to infinity first. The walks can have distinct positive jump rates and the reaction rate can be finite and positive or infinite.

两种粒子在格点上随机游走，相遇时成对湮灭。初始密度差为 δ，多数粒子的跳率为 b。二维时，少数粒子密度的负对数渐近于 πbδt/log t。三维起，线性衰减率由密度 δ 的移动陷阱模型给出。一维中，每对不等的正泊松强度都使原预测失效，初始强度二比一时对数衰减代价的上极限至多为预测的 9−6√2 倍。

Zirun Nie. The moving-trap conjecture for two-species annihilation. Preprint, version 1.0, 27 December 2026. https://github.com/GhoulRabbit/annihilation-moving-trap-conjecture/tree/v1.0
