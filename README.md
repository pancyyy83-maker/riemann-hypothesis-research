# Riemann hypothesis research notes

This repository collects 22 Chinese-language working notes on theta periods, zero-free regions and a quadratic Hecke L-function of modulus 13 over the Eisenstein integers. The English guide links each note to its computations. An [interactive introduction](https://pancyyy83-maker.github.io/riemann.html) shows how the roots of the same quartic change with the prime.

## A check you can reproduce

The [quartic-field note](notes/借用公开路线的四次域根数与低高度无零点-2026-11-21.md) studies the polynomial `g(x) = (x² − x)² + (x² − x) + 1`. Modulo 43 its roots are 3, 20, 24 and 41. Modulo 199 it has none, although both primes leave remainder 4 modulo 39.

The [height-103 note](notes/模13的119个临界零点与根数窗口-2026-11-21.md) reports 119 simple nontrivial zeros of the associated Hecke L-function for imaginary parts greater than 0 and at most 103. All lie on the line with real part ½. The appendix uses interval bounds and prints the 119 enclosing intervals. This count concerns one function over a finite height range. [LMFDB entry for the same L-function](https://www.lmfdb.org/L/2/39/39.38/c0/0/0)

From the repository root, run the certificate with Python 3 and its standard library.

```sh
python checks/hecke_zeros_103.py
```

The output includes `positive zeros 119 denominator 262144`. Each printed left numerator `k` specifies the open interval from `k / 262144` to `(k + 1) / 262144`. All 13 Python checks ran successfully with CPython 3.15.1 on December 4, 2026.

## What the checks establish

- The two early parameter drafts use exact rational arithmetic for their finite inequalities. The analytic conclusions depend on the moment-extension argument and the cited analytic inputs. Run the [0.874468 certificate](notes/小幅推进证书-0.874468.py) and the [0.874467496501 certificate](notes/继续优化证书-0.874467496501.py) with Python 3.
- For the modulus-13 project, a bound at arbitrarily large heights remains open. The [short-factor note](notes/模13余和的短因子展开与有理角色匹配-2026-11-21.md) identifies the outstanding estimate in its equation (12).
- The [Chinese reading guide](notes/Alpoge证明导读.md) discusses Jimmie Adriazola’s 297-page reconstruction of Alpöge’s argument and identifies conditional steps in that manuscript. The guide follows the [author’s November 25 revision](https://github.com/jimjamzola/RH-Alpoge-Reconstruction/blob/9eefc08b0819728d4dd2ef0568b49a61251af111/manuscript/main.pdf).

## Reading index

The notes retain their original filenames. The 11 appendix programs in [checks/](checks/) are direct copies of the Python blocks in the notes. The two original standalone certificates sit beside their drafts in [notes/](notes/). Links between notes and math delimiters have been adapted for reading on GitHub.

<details>
<summary>Theta periods and parameter drafts</summary>

- [Local projections and reflection energy](notes/黎曼猜想研究记录-2026-11-02.md)
- [Conjugate duality over the Eisenstein integers](notes/艾森斯坦环与共轭双对偶-2026-11-02.md)
- [Cubic theta periods and asymmetric heights](notes/三次theta对角周期与非对称高度-2026-11-02.md)
- [Ninefold theta periods and a stable Mellin kernel](notes/九重theta周期与稳定Mellin核-2026-11-02.md)
- [A weighted probe for the four-fifths target](notes/五分之四目标与Λ权探针-2026-11-02.md)
- [Attempt to close the four-fifths argument](notes/五分之四闭合尝试-2026-11-02.md)
- [Parameter draft at 0.874468](notes/小幅推进到0.874468-证明草稿.md)
- [Conditional parameter refinement to 0.874467496501](notes/继续优化到0.874467496501-补充证明.md)

</details>

<details>
<summary>From theta periods to modulus 13</summary>

- [From ninefold theta periods to the critical exponent](notes/黎曼猜想续稿-2026-11-20.md)
- [Cross-norm signs and the common dual lattice](notes/跨范数符号与共同对偶格-2026-11-20.md)
- [Prime differences, quadratic forms and twists](notes/模13素数差的窗口与二次扭曲-2026-11-21.md) · [Python check](checks/prime_difference_window.py)
- [Endpoint windows and completely split primes](notes/双和的端点窗口与完全分裂素数-2026-11-21.md) · [Python check](checks/split_prime_examples.py)
- [Prime 43 and a sum-of-squares criterion](notes/素数43与端点双和的平方和判据-2026-11-21.md) · [Python check](checks/prime_43_sums.py)
- [Short power windows for the untwisted integral](notes/模13无扭曲积分的短幂窗口-2026-11-21.md)
- [Moment cancellation and congruence sieving](notes/远素数对的矩消去与同余筛选-2026-11-21.md) · [Python check](checks/congruence_sieve.py)
- [Logarithmic windows for the untwisted integral](notes/模13无扭曲积分的对数短窗口判据-2026-11-21.md) · [Python check](checks/logarithmic_window.py)

</details>

<details>
<summary>Quartic root counts and Hecke zeros</summary>

- [Quartic root counts and a low-height zero-free region](notes/借用公开路线的四次域根数与低高度无零点-2026-11-21.md) · [Python check A](checks/low_height_rectangle.py) · [Python check B](checks/quartic_root_window.py)
- [The 119 critical-line zeros and root-count windows](notes/模13的119个临界零点与根数窗口-2026-11-21.md) · [Python check](checks/hecke_zeros_103.py)
- [Spectral truncation and twisted integral lattices](notes/模13根数整窗的谱截断与扭曲整格-2026-11-21.md) · [Python check](checks/spectral_truncation.py)
- [Five-sixths truncation and two-prime signs](notes/模13固定角色的五分之六截断与双素数符号-2026-11-21.md) · [Python check](checks/fixed_character_truncation.py)
- [Short-factor expansion and rational character matching](notes/模13余和的短因子展开与有理角色匹配-2026-11-21.md) · [Python check](checks/short_factor_remainder.py)

</details>

<details>
<summary>Reading guide</summary>

- [Reading Adriazola’s reconstruction of Alpöge’s argument](notes/Alpoge证明导读.md)

</details>
