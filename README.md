# C_13b Upper Bound Record: Lebesgue's Convex Universal Cover

## Certified Result

$$C_{13b} < \frac{26377573257}{31250000000} = 0.844082344224$$

- **Certified area enclosure**: `[0.84408234422329846695, 0.84408234422329846696]`
- **Prior record (`NW2026-13bC`)**: `< 0.844083153299407`
- **Strict gain over `NW2026-13bC`**: `> 8.09075e-7` (`0.000000809075...`)
- **Strict gain over `Gu2026` (`< 0.84408618768656634`)**: `> 3.84384e-6`
- **Verifier**: [verify_c13b.py](file:///Users/ntiruviluamala/math-wave/records/C_13b/verify_c13b.py) (standalone Python 3 stdlib, zero floats, outward-rounded integer interval arithmetic at `SCALE = 10^55`, degree-24 Taylor models with rigorous remainder intervals)
- **Runtime**: `~0.88s` (`python3 -W error verify_c13b.py`, zero warnings)
- **Planted negative controls**: `8/8` strictly rejected

## Mathematical Improvement Over `Gu2026` / `NW2026-13bC`

The cover $\Omega$ uses the exact convex boundary structure of Alex Gu (`Gu2026`, MIT license): straight segments, six unit-radius circular arcs, and the reflected algebraic curve $\Gamma(s)$ for $s \in [-1, 1]$. Sections 1, 3, 4, 5, and 6 of Gu's proof remain unchanged verbatim.

In `NW2026-13bC`, the four parameters $(a, b_0, c_0, \tan(\delta/2))$ were driven to the KKT local minimum of Gu's original Chord Lemma (Section 2), where three constraints became simultaneously tight (`m_0 = 0`, `m_2 = 0`, and corner convexity at $R$). That bottleneck came from two artificial restrictions in Section 2:

1. **Endpoint linearization of convex support-parameter maps**: For $y \in SK \cap RU$, the diameter constraints $|y - N(-b)| \le 1$ and $|y - L(d)| \le 1$ give $-b \ge \beta(y)$ and $d \ge \chi(y)$, where $\beta$ and $\chi$ are strictly convex along $RU$. Gu linearized $\beta$ and $\chi$ at the endpoint $y = U$, forcing the derivative $m_2$ along $RU$ at $U$ to be nonnegative. Instead, we linearize $\beta$ and $\chi$ at an interior point
   $$y_* = U + \tau (R - U), \qquad \tau \in (0, 1),$$
   with $b_* = -\beta(y_*)$, $d_* = \chi(y_*)$, $P_b = y_* - N(-b_*)$, $P_c = y_* - L(d_*)$, $G_b = P_b / (P_b \cdot j)$, and $G_c = P_c / (P_c \cdot k)$. Since $|P_b| = |P_c| = 1$ and $P_b \cdot j, P_c \cdot k > 0$, projecting $y - N(-b)$ onto $P_b$ and $y - L(d)$ onto $P_c$ yields the globally valid linear lower bounds
   $$-b \ge -b_* + G_b \cdot (y - y_*), \qquad d \ge d_* + G_c \cdot (y - y_*).$$

2. **Optimized exact unit dual vectors $(A_0, H_0)$**: To upper-bound $h_K(-n_2)$ from $x \in K$ and $M(d) \in K$, Gu fixed $A_0 = L(c_0) - R$ and $H_0 = L(c_0) - M(d_0)$, which are tailored to $d = d_0$ at $y = U$ rather than $d = d_*$ at $y = y_*$. Any pair of unit vectors $A_0, H_0 \in S^1$ satisfying $-n_2 = \lambda A_0 + \mu H_0$ with $\lambda > 0$, $\mu > 0$, and $(H_0)_2 < 0$ yields the valid diameter bound
   $$h_K(-n_2) \le \lambda(1 + A_0 \cdot x) + \mu(1 + H_0 \cdot M(d)).$$
   We parameterize $A_0 = \mathrm{half\_angle}(t_A)$ and $H_0 = \mathrm{half\_angle}(t_H)$ by exact rationals $t_A, t_H$, so $|A_0| = |H_0| = 1$ identically without square roots.

Combining both steps gives the affine lower bound
$$g_K(\delta) \ge m_* + g_x \cdot (x - R) + g_y \cdot (y - y_*)$$
on $RU \times RU$, where
$$m_* = S y_* \cdot n_0 - N(b_*) \cdot n_1 - \tfrac{1}{2} - \lambda(1 + A_0 \cdot R) - \mu(1 + H_0 \cdot M(d_*)),$$
$$g_x = -\lambda A_0, \qquad g_y = S n_0 + (\sin\delta)\,G_b - \mu (H_0)_2 G_c.$$
Because this lower bound is affine in $(x, y)$, verifying strict positivity at all four corners $(R, U), (R, R), (U, U), (U, R)$ certifies $g_K(\delta) > 0$ on all of $RU \times RU$ (and symmetrically $g_K(-\delta) > 0$), contradicting $g_K(-\delta) g_K(\delta) \le 0$.

## Exact Rational Parameters

| Parameter | Exact Rational | Decimal |
| --- | --- | --- |
| `a` | `12616682 / 100000000` | `0.12616682` |
| `b0` | `3486604 / 100000000` | `0.03486604` |
| `c0` | `12656072 / 100000000` | `0.12656072` |
| `tan(delta/2)` | `5797250 / 100000000` | `0.05797250` |
| `tau` | `7764733 / 100000000` | `0.07764733` |
| `tA` | `-66362064 / 100000000` | `-0.66362064` |
| `tH` | `-27110242 / 100000000` | `-0.27110242` |

## Reproduction

```bash
python3 -W error /Users/ntiruviluamala/math-wave/records/C_13b/verify_c13b.py
```

Checks performed:
- Upgraded Section 2 dual Chord Lemma corner bounds (`val(R, U) > 1.56e-8`, `val(R, R) > 4.31e-7`, `dx > 2.88e-4`) and ray extensions
- Boundary convexity and cyclic normal ordering at all corners (`det(T - Q, nu(R, U)) > 1.14e-8`)
- Sprague arc support projections, lower-left chord separation inequalities, top monotonicity, and exact dihedral symmetry preimage identities
- Degree-24 Taylor-Jet regularity, curvature (`det(Gamma', Gamma'') > 4.83e-7`), and branch checks on $\Gamma(s)$ over $[-1, 1]$
- Exact area sum `polygon + arcs + curve` strictly below `26377573257 / 31250000000 = 0.844082344224`
- 8/8 planted negative controls rejected (including `NC6`: setting `tau = 0` fails by `-1.187e-3`, and `NC7`: reverting `A0, H0` to Gu's fixed vectors fails by `-1.308e-4`, confirming both upgrades are essential)

## Attribution

Builds directly on the convex universal cover construction and zero-float interval framework of Alex Gu (`Gu2026`, `FireflySentinel/optimization-constants-llm-experiment @ c9a9682`, MIT license) and the four-parameter KKT refinement of Devin Wright (`NW2026-13bC`).
