# The moving-trap conjecture for two-species annihilation

Zirun Nie · Qiuzhen College, Tsinghua University · 27 December 2026 · Version 4.0

[Paper](paper.pdf) · [Source](paper.tex) · [Paper page](https://ghoulrabbit.github.io/annihilation-moving-trap-conjecture/) · [Citation](CITATION.cff) · [Checksums](SHA256SUMS)

The moving-trap conjecture for two-species annihilation holds in dimensions d ≥ 2 and fails on the line. On the line with equal jump rates and Poisson counts, the exact decay exponent is the same at all positive reaction rates.

## Original problem

[Drewitz, Gärtner, Ramírez and Sun, Section 1.3.3](https://arxiv.org/pdf/1010.3958v4#page=4)

Does the minority density decay at the logarithmic rate of survival among Poisson traps at the excess density?

Drewitz, Gärtner, Ramírez and Sun asked for the constant beyond the decay orders proved by Bramson and Lebowitz. Write δ for the initial density gap and b for the majority jump rate. In the plane the negative logarithm of minority density is asymptotic to π b δ t/log t. Above dimension two its linear rate is the annealed exponent of the independent moving-trap model.

On the line, for every pair of unequal positive Poisson intensities the trap prediction strictly overestimates the logarithmic cost. At a two-to-one ratio the limit superior of the cost divided by the prediction is below 0.3770618. These results allow distinct positive jump rates and any fixed positive reaction rate, including instantaneous reaction.

## The fixed-bias exponent on the line

For instantaneous reaction, Theorem 15.1 gives −log ρ(t) ∼ ℛ√t at every fixed bias. The coefficient ℛ is the infimum of the initial relative entropy plus the transport cost over signed density paths with positive terminal charge in some region. The result covers independent Poisson counts and also one particle per site with independent random signs.

Theorem 13.1 gives a path large deviation principle for the charge at every positive reaction rate. The lower bound uses a change of jump rates limited by the target mass in each cell. A single survivor has vanishing empirical mass. Proposition 12.1 shows how to obtain a positive density from one survivor at arbitrarily small extra cost under instantaneous reaction. At finite reaction rates the limit superior of −log ρ(t)/√t is at most ℛ.

Theorem 18.1 proves equality at all finite positive reaction rates for Poisson initial counts and a common jump rate. The proof uses reflection of signed transport on a time grid to bring the regions of low majority density to one common centre. Corollary 18.2 gives a symmetric minimizing evolution. At a two-to-one Poisson ratio, Corollary 18.3 shows that the cost is less than 0.358141 times the trap prediction at equal jump rates.

At every positive reaction rate, sending time to infinity before sending δ to zero gives the exact coefficient of δ²√t. Theorem 9.1 expresses it by a two-phase heat equation. At common jump rate a and limiting initial charge variance σ² the coefficient is √(πa)/σ².

## 两种粒子湮灭的移动陷阱猜想

两种粒子在格点上独立随机游走，相遇时成对湮灭。少数粒子密度的对数衰减率，是否与在过剩密度的移动陷阱中存活的代价一致？设初始密度差为 δ，多数粒子的跳率为 b。二维时，少数粒子密度的负对数渐近于 πbδt/log t。三维起，线性衰减率由移动陷阱模型给出。一维中，每对不等的正泊松强度都使原预测失效。初始强度二比一时，对数衰减代价与预测值之比的上极限小于 0.3770618。

第三版给出一维即时湮灭在任意固定正密度差下的精确渐近式 −log ρ(t) ∼ ℛ√t。常数 ℛ 是所有终点在某个区域有正净荷的密度路径中，初始相对熵与输运代价之和的下确界。证明的关键是从一个幸存粒子得到正密度的幸存粒子，同时让新增的指数代价任意小。净荷路径大偏差原理还覆盖有限正反应率，此时 ℛ 给出对数衰减代价上极限的上界。

第四版进一步证明，泊松初态且两类粒子跳率相同时，任意有限正反应率和即时湮灭有相同的精确常数 ℛ。关键一步是对各时刻的带符号输运一起做反射重排，把少数粒子在不同时间经过的低密度区域移到同一中心。最优演化可以取关于原点对称且净荷沿半径单调不增。初始泊松强度二比一、跳率相同时，真实衰减代价低于移动陷阱预测的 0.358141 倍。

先令时间趋于无穷，再令 δ 趋于零，一维近临界的精确系数由两相热方程的变分问题给出。同速 a 时，令 σ² 为初始净粒子数的极限方差，δ²√t 的系数为 √(πa)/σ²。

## Verification

The proofs are analytic. The reproducible checks cover finite systems, algebraic identities and certified bounds for two trial integrals. No Lean formalization is included.

Run `python polar.py --verify` with the Python 3 standard library and assertions enabled. The command runs the earlier [checks](checks.py) and [interval certificate](cost.py) plus the [fixed-bias checks](fixed.py). Version 4 adds the [polarization checks](polar.py) with [output](polar.txt) and the [two-stage certificate](trial.py) with [output](trial.txt). See the [scope and commands](VERIFICATION.md), [earlier results](results.json), [interval bounds](cost.txt) and [additional results](fixed.txt).

Compile `paper.tex` three times with XeLaTeX using Times New Roman and TeX Gyre Termes Math.

## Versions and citation

* [Version 1.0](https://github.com/GhoulRabbit/annihilation-moving-trap-conjecture/tree/v1.0) gives the dimensional classification and the strict one-dimensional improvement.
* [Version 2.0](https://github.com/GhoulRabbit/annihilation-moving-trap-conjecture/tree/v2.0) adds the certified integral estimate and the exact small-bias coefficient.
* [Version 3.0](https://github.com/GhoulRabbit/annihilation-moving-trap-conjecture/tree/v3.0) adds the path large deviation principle and the fixed-bias exponent for instantaneous reaction.
* [Version 4.0](https://github.com/GhoulRabbit/annihilation-moving-trap-conjecture/tree/v4.0) gives the common finite-rate and instantaneous exponent for equal speeds and Poisson counts, a symmetric minimizer and the bound 0.358141.

Zirun Nie. The moving-trap conjecture for two-species annihilation. Preprint, version 4.0, 27 December 2026. https://github.com/GhoulRabbit/annihilation-moving-trap-conjecture/tree/v4.0
