# DRNE-JW

Companion code for *Distributionally Robust Games with Joint Exogenous and Strategic Ambiguity: Distributed Nash Equilibrium Seeking*, by Sichen Qian, Hongzhe Liu, Jianing Chen, Wenwu Yu, and Marios M. Polycarpou. *Automatica* Regular Paper submission, 2026.

Five regional producers choose day-ahead offers under uncertain residual demand and rival execution. The joint ambiguity model gives exogenous and strategic deviations separate quadratic transport budgets. Section 6 tests the distributed projected dynamics, their equilibrium certificates, and out-of-period performance on European electricity-market data.

```text
run_drtspd_simulations.m        Master script with local solvers and verification routines
market_data_processed.csv      Five-region hourly input archive
drtspd_results.mat             Reference draws, states, equilibria and certificates
simulation_report.md           Table 1, full-precision checks and data audit
table_ambiguity_comparison.tex  Table 2 in manuscript units
figures/                       Nine EPS, editable FIG and 600 dpi PNG panels; three previews
CITATION.cff                   Software citation metadata
LICENSE                        Code license and upstream data notice
```

## Reproduction

Use MATLAB R2024a with its JVM and Times New Roman (regular, italic and bold) for the publication exports. The numerical workflow uses base MATLAB. The reference platform is 64-bit Windows. The optional environment variable `DRTSPD_FONT_DIR` selects a font directory. Open MATLAB in the repository root and run one of the following.

**Full study** — regenerate Tables 1–2, Figs. 1–3, the MAT file and the verification report.

```matlab
setenv('DRTSPD_MODE','full')
run('run_drtspd_simulations.m')
```

**Redraw** — reconstruct the panels and tables from the stored scientific arrays and re-evaluate their checks.

```matlab
setenv('DRTSPD_MODE','redraw')
run('run_drtspd_simulations.m')
setenv('DRTSPD_MODE','')
```

The script reports 61 numerical checks and 55 comparisons with printed manuscript values, including all 30 cells of Table 2. The default mode is `full`. Both commands write beside the script. To rebuild the processed CSV independently, place only the master script and the official `time_series_60min_singleindex.csv` in a fresh directory and run the full study there. An existing raw download can also be supplied through `DRTSPD_OPSD_RAW`. With neither the processed input nor a local raw table, the script downloads the versioned source and verifies its SHA-256.

## Data and preprocessing

The input is the **Open Power System Data (OPSD) Time Series, version 2020-10-06**, using ENTSO-E Transparency Platform load, wind and solar series for Germany, Austria, France, Belgium and the Netherlands, in that order. [OPSD data and documentation](https://doi.org/10.25832/time_series/2020-10-06) · [Hourly single-index CSV](https://data.open-power-system-data.org/time_series/2020-10-06/time_series_60min_singleindex.csv)

1. Retain UTC records from 2015 onward with a finite, positive day-ahead load forecast $F_{it}$ in all five regions. This gives 50,350 distinct hours. Two gaps account for 48 missing clock hours.
2. The first 30,350 rows form the archive (2015-01-01 01:00 to 2018-06-19 14:00 UTC). The final 20,000 form the chronological holdout (2018-06-19 15:00 to 2020-09-30 22:00 UTC).
3. For region $i$ and UTC hour of day $h$, let $G_{ih}$ be the archive mean of actual wind plus solar generation over records with both values finite and nonnegative. Wind is total wind for DE, BE and NL and onshore wind for AT and FR. The descriptive 90th percentile of the renewable-to-load ratio also requires finite, positive actual load. Forecast completeness determines the retained rows; renewable completeness determines the climatology fit.

With $C_i$ in MW and $h(t)$ in UTC, the normalized residual-demand covariate is

$$
\xi_{it}=0.62+0.88\,\frac{F_{it}-G_{i,h(t)}}{C_i}.
$$

| Quantity | DE | AT | FR | BE | NL |
|---|---:|---:|---:|---:|---:|
| $C_i$ (MW) | 80,000 | 13,000 | 100,000 | 15,000 | 24,000 |
| Model lower support $L_i$ | 0.46 | 0.60 | 0.61 | 0.69 | 0.50 |
| Model upper support $U_i$ | 1.40 | 1.42 | 1.50 | 1.42 | 1.43 |
| Two-hop rival $f(i)$ | AT | DE | BE | NL | FR |
| One-hop rival $n(i)$ | FR | BE | DE | AT | DE |

All observed covariates lie strictly inside the listed intervals. The one-dimensional DKW radius is $(U_i-L_i)[\log(2/0.01)/(2K)]^{1/4}$. Each region is sampled with replacement from its own archive marginal. The joint confidence guarantee of 0.95 concerns these archive draws. The chronological holdout measures transfer to later market conditions.

## Conditional strategic kernel

Only the coordinates $(f(i),n(i))$ move. Let $y=(x_{f(i)},x_{n(i)})$, let $\Pi$ clip each component to $[0.30,0.65]$, and let $E_i(v)$ insert $v$ at these two positions of $x_{-i}$. The basis directions are $b_1=(0.8,0.6)$ and $b_2=(0.6,-0.8)$. Let $m_i$ be the archive median of $\xi_i$, and set

$$
q_i(z)=0.2+0.6\,\mathbf{1}_{\{z\ge m_i\}},\qquad
\pi=0.8,\qquad d=\frac{0.09}{1.05\sqrt{\pi}}.
$$

Conditional on the offer profile and $z$, the implementation uses the following five-atom law, with coincident projected atoms counted with their combined mass.

$$
\begin{aligned}
\mathbb K_i^\star(\mathrm dy_{-i}\mid x_{-i},z)
={}&(1-\pi)\,\delta_{x_{-i}}(\mathrm dy_{-i})\\
&+\frac{\pi}{2}\sum_{j=1}^2\left[
q_i(z)\,\delta_{E_i(\Pi(y+d b_j))}(\mathrm dy_{-i})
+(1-q_i(z))\,\delta_{E_i(\Pi(y-d b_j))}(\mathrm dy_{-i})
\right].
\end{aligned}
$$

Projection bounds every active displacement by $d$. At the midpoint of the offer box every signed atom fits, so the uniform RMS bound is attained: $\rho_i^\star=\sqrt{\pi}\,d=0.0857142857$. For Fig. 3(b), `stochastic` integrates the atoms analytically because the cost is affine in rival offers conditional on $z$. It computes each player's constrained best response and takes the largest improvement. The archive medians and the posted dual anchors are fixed before drawing any private sample.

## Solvers and verification map

Offers lie in $[0.30,0.65]$. The curvature vector is $(2.0,2.1,2.0,2.1,2.0)$, the price vector is $(0.92,1.00,0.96,1.04,0.94)$, and $(e,r,c,h)=(0.50,0.08,0.12,0.018)$. The multiplier floor is $(0.92,0.36)$. The baseline uses $K=(20,50,120,300,800)$, the $K_{2,3}$ graph, $(\varepsilon,\rho)=(0.16,0.09)$ and $\nu=\mu_z=0.65$. All random draws use `rng(20261124,'twister')`. The 80 independent Monte Carlo replications use nested prefixes at $K=10,30,100,300,1000,3000,10000$. Sample indices are saved in `baseIndex`, `scaling.index` and `mc.index`.

| Manuscript | Local routines in `run_drtspd_simulations.m` | Output or verification |
|---|---|---|
| Table 1 | `settings`, `monotonicity`, `gains`, `assumptionAudit` | `simulation_report.md`. Baseline $\underline\mu_F=1.215507564$, reported conservatively as $1.215$ |
| Table 2 | `ambiguityStudy`, `ambiguityTable` | `table_ambiguity_comparison.tex`. Offer differences at each model's equilibrium; cost increments at the common SAA profile |
| Fig. 1(a), (b) | `dynamicsStudy`, `integrateStiff` | `fig1a_offers`, `fig1b_errors`. Maximum regional equilibrium displacement $3.37742\times10^{-4}$ p.u. |
| Fig. 1(c) | `scalingStudy`, `projectedRHS` | `fig1c_scaling`. Euclidean-to-weighted error ratio 253.13 at $K=5000$ |
| Fig. 2(a) | `certificateStudy`, `certificates`, `robustGap` | `fig2a_certificates`. Original-game gap $1.43119\times10^{-7}$ at $\nu=0.65$ |
| Fig. 2(b), (c) | `ambiguityStudy`, `equilibrium`, `robustGap` | `fig2b_response`, `fig2c_exploitability`. One budget at a time, from 0.6 to 1.4 times baseline |
| Fig. 3(a) | `statisticalStudy`, `wasserstein`, `wilson` | `fig3a_coverage`. Per-replication joint statistic $\max_i W_{2,i}/\varepsilon_i$ |
| Fig. 3(b) | `statisticalStudy`, `stochastic` | `fig3b_holdout`. Fixed $\nu=1$; median holdout gap $2.489\times10^{-4}$ to $1.744\times10^{-4}$ |
| Fig. 3(c) | `statisticalStudy`, `populationLimits` | `fig3c_limits`. $\nu_K=10/K$; fixed $\rho$ and shrinking $\rho(10/K)^{1/4}$; limit separation $0.0139624$ p.u. |

The vectorized local saddle solve stops at a projected dual residual of $1.3\times10^{-12}$. The equilibrium fixed-point tolerance is $2\times10^{-12}$, the unilateral root tolerance is $2\times10^{-13}$, and the allowed global primal–dual width is $1.5\times10^{-8}$. The full projected ODE retains all 25 estimates, 10 multipliers and $5\sum_i K_i$ sample coordinates. The two-stage L-stable SDIRK method uses a baseline logarithmic mesh of 0.030, a half-mesh cross-check and a slow-stage tolerance of $3\times10^{-12}$. The independent short-window `ode45` check uses relative/absolute tolerances $2\times10^{-8}/2\times10^{-11}$; the scaling experiment uses $2\times10^{-5}/2\times10^{-8}$.

## License and citation

The code is distributed under the [MIT License](LICENSE). The processed CSV and source-derived observations retain their upstream data terms. Credit Open Power System Data (2020), *Data Package Time Series*, version 2020-10-06, and the ENTSO-E Transparency Platform. The transformation from the source series is described above. [OPSD attribution](https://data.open-power-system-data.org/time_series/2020-10-06) · [ENTSO-E data reuse](https://transparency.entsoe.eu/content/static_content/download?path=%2FStatic+content%2Fterms+and+conditions%2F220218_List_of_Data_available_for_reuse.pdf)

```bibtex
@unpublished{Qian2026DRNE,
  author = {Qian, Sichen and Liu, Hongzhe and Chen, Jianing and Yu, Wenwu and Polycarpou, Marios M.},
  title  = {Distributionally Robust Games with Joint Exogenous and Strategic Ambiguity: Distributed Nash Equilibrium Seeking},
  year   = {2026},
  note   = {Automatica Regular Paper submission}
}
```
