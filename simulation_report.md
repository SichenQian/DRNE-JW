# Numerical verification

MATLAB 2024a. Mersenne Twister seed 20261124. 61/61 numerical checks and 55/55 published values passed.

## Table 1 and manuscript values

Full precision is retained in the MAT file. Limits below use the precision or the inequality printed in the paper. Table 2 uses thousandths for both quantities. The Fig. 1a distance is the maximum absolute regional difference.

| Quantity | Computed | Accepted lower | Accepted upper |
|---|---:|---:|---:|
| Table 1: Hessian upper bound | 2.11710522583 | -Inf | 2.12 |
| Table 1: minimum LMI eigenvalue | 0.0647584198684 | 0.064 | Inf |
| Table 1: baseline monotonicity | 1.21550756406 | 1.215 | Inf |
| Table 1: minimum fixed-design monotonicity | 1.2299166088 | 1.229 | Inf |
| Table 1: consensus gain | 210.42808148 | 210.425 | 210.435 |
| Table 1: slow gain | 7.36097855906e-08 | 7.3605e-08 | 7.3615e-08 |
| Table 1: fast gain | 0.00995045212807 | 0.0099495 | 0.0099505 |
| Table 1: time scale | 3.59981205981e-06 | 3.55e-06 | 3.65e-06 |
| Table 1: decay rate | 1.5323052554e-09 | 1.525e-09 | 1.535e-09 |
| Table 1: execution RMS radius | 0.0857142857143 | 0.08565 | 0.08575 |
| Fig. 1a: maximum regional offer distance | 0.000337741832314 | 0.0003375 | 0.0003385 |
| Fig. 1c: smallest weighted error (%) | 0.415407244976 | 0.415 | 0.425 |
| Fig. 1c: largest weighted error (%) | 0.416332466782 | 0.415 | 0.425 |
| Fig. 1c: smallest Euclidean error (%) | 51.104566644 | 51.05 | 51.15 |
| Fig. 1c: largest Euclidean error (%) | 105.320779699 | 105.25 | 105.35 |
| Fig. 1c: ratio at K=5000 | 253.126070128 | 252.5 | 253.5 |
| Fig. 2a: original DR gap | 1.43118515816e-07 | 1.425e-07 | 1.435e-07 |
| Fig. 2a: posterior certificate | 0.000681872868804 | 0.0006815 | 0.0006825 |
| Fig. 2a: prior certificate | 0.51722213788 | 0.5165 | 0.5175 |
| Fig. 2a: posterior slope | 0.988679460087 | 0.9885 | 0.9895 |
| Fig. 2a: DR-gap slope | 1.9792855172 | 1.9785 | 1.9795 |
| Fig. 3b: first holdout median | 0.00024889789048 | 0.00024885 | 0.00024895 |
| Fig. 3b: last holdout median | 0.000174417873264 | 0.00017435 | 0.00017445 |
| Fig. 3b: fixed-weight holdout limit | 0.000173049210679 | 0.00017295 | 0.00017305 |
| Fig. 3c: limit separation | 0.0139623582295 | 0.01395 | 0.01405 |
| Table 2: DE Exog.-SAA offer | -5.7289069193 | -5.7295 | -5.7285 |
| Table 2: DE Exog.-SAA cost | 85.6923628347 | 85.6915 | 85.6925 |
| Table 2: AT Exog.-SAA offer | -5.45604134794 | -5.4565 | -5.4555 |
| Table 2: AT Exog.-SAA cost | 85.6970822414 | 85.6965 | 85.6975 |
| Table 2: FR Exog.-SAA offer | -5.7288433014 | -5.7295 | -5.7285 |
| Table 2: FR Exog.-SAA cost | 86.192805035 | 86.1925 | 86.1935 |
| Table 2: BE Exog.-SAA offer | -5.45703373435 | -5.4575 | -5.4565 |
| Table 2: BE Exog.-SAA cost | 86.2009199182 | 86.2005 | 86.2015 |
| Table 2: NL Exog.-SAA offer | -5.71253494627 | -5.7135 | -5.7125 |
| Table 2: NL Exog.-SAA cost | 85.9756818122 | 85.9755 | 85.9765 |
| Table 2: DE Prod.-Exog. offer | -6.57844604216 | -6.5785 | -6.5775 |
| Table 2: DE Prod.-Exog. cost | 7.06757189845 | 7.0675 | 7.0685 |
| Table 2: AT Prod.-Exog. offer | -6.31522158544 | -6.3155 | -6.3145 |
| Table 2: AT Prod.-Exog. cost | 7.27645329781 | 7.2755 | 7.2765 |
| Table 2: FR Prod.-Exog. offer | -6.60774249085 | -6.6085 | -6.6075 |
| Table 2: FR Prod.-Exog. cost | 7.36112210249 | 7.3605 | 7.3615 |
| Table 2: BE Prod.-Exog. offer | -6.20802478322 | -6.2085 | -6.2075 |
| Table 2: BE Prod.-Exog. cost | 7.76616139436 | 7.7655 | 7.7665 |
| Table 2: NL Prod.-Exog. offer | -6.56057662639 | -6.5615 | -6.5605 |
| Table 2: NL Prod.-Exog. cost | 7.25298121378 | 7.2525 | 7.2535 |
| Table 2: DE Joint-Prod. offer | 0.0128989766159 | 0.0125 | 0.0135 |
| Table 2: DE Joint-Prod. cost | 0.0128490286635 | 0.0125 | 0.0135 |
| Table 2: AT Joint-Prod. offer | 0.0060771530897 | 0.0055 | 0.0065 |
| Table 2: AT Joint-Prod. cost | 0.00706182951737 | 0.0065 | 0.0075 |
| Table 2: FR Joint-Prod. offer | 0.0133140117501 | 0.0125 | 0.0135 |
| Table 2: FR Joint-Prod. cost | 0.013754872342 | 0.0135 | 0.0145 |
| Table 2: BE Joint-Prod. offer | 0.00633414401652 | 0.0055 | 0.0065 |
| Table 2: BE Joint-Prod. cost | 0.00762997452519 | 0.0075 | 0.0085 |
| Table 2: NL Joint-Prod. offer | 0.00782695344914 | 0.0075 | 0.0085 |
| Table 2: NL Joint-Prod. cost | 0.00882352405374 | 0.0085 | 0.0095 |

The gain thresholds are gamma > 140.285387653, alpha < 1.47219571181e-07, beta < 0.0199009042561 and tau < 7.19962411961e-06. The minimum eigenvalues of the two gain matrices are 0.0832744410343 and 1.5323052554e-09.

## Data and sampling

OPSD 2020-10-06 supplied 50350 common forecast hours, with 30350 archive hours and 20000 holdout hours. There are 2 gaps comprising 48 missing clock hours. The maximum number of holdout rows entering any fitted climatology is 0. The maximum reconstruction errors in forecast (MW), climatology (MW), normalized demand and renewable share are 0, 4.911e-11, 5.107e-15 and 3.886e-16.

| Region | Support | Observed range | Archive median | Kernel RMS bound |
|---|---:|---:|---:|---:|
| DE | [0.46, 1.40] | [0.8012492419, 1.33346454] | 1.072477533 | 0.08571428571 |
| AT | [0.60, 1.42] | [0.8277945191, 1.348820441] | 1.054216837 | 0.08571428571 |
| FR | [0.61, 1.50] | [0.8530922186, 1.431633322] | 1.052299122 | 0.08571428571 |
| BE | [0.69, 1.42] | [0.9586241105, 1.363453381] | 1.151130317 | 0.08571428571 |
| NL | [0.50, 1.43] | [0.7197084751, 1.366477158] | 1.065502489 | 0.08571428571 |

Across 80 independent replications the joint archive coverage ranged from 1.000 to 1.000. The chronological holdout has its own empirical distribution. Its median SNE gaps run from 0.00024889789048 to 0.000174417873264.

Raw SHA-256 is `6a7f2bc571314cbf9c321cc03437691cd4be95c3a6f075e60ff99e8035c704c8`. Processed SHA-256 is `a271711ae38622926f090818e1b93dba8bee36b25c80a1c839d00dea07339ae8`.

## Numerical checks

| Item | Quantity | Value | Signed margin | Result |
|---|---|---:|---:|---|
| Assump. 4(i) | min a | 2 | 2 | PASS |
| Assump. 4(ii) | max Hessian norm bound | 2.11710522583 | 0.0171052258292 | PASS |
| Thm. 8 / Prop. 9(ii) | original NE, upper DR gap | 4.4408920985e-16 | 1.49999995559e-08 | PASS |
| Thm. 8 | maximum global primal-dual width | 4.56301663121e-13 | 1.49995436983e-08 | PASS |
| Prop. 9(i) | measured unilateral cost slope | 0.0375581128122 | 0.428374329873 | PASS |
| Prop. 9(iii) | unrestricted optimal multiplier margin | 0.104496128982 | 0.104496128982 | PASS |
| Prop. 9(iii), (9) | box above transport upper threshold | 0 | 0 | PASS |
| Lem. 10 | min eig M | 0.0647584198684 | 0.0647584198684 | PASS |
| Lem. 11 | Danskin difference error | 5.58350587987e-12 | 1.99944164941e-08 | PASS |
| Prop. 12(i) | max regularized cost increment | 1.01221731122e-05 | 5.04763585707e-06 | PASS |
| Prop. 12(ii) | max posterior | 0.000681872868804 | 0.00050548750215 | PASS |
| Prop. 12(iii) | minimum dual floor clearance | 0.0879083634507 | 0.0879083634507 | PASS |
| Prop. 12(iii) | interior linear bound minus posterior | 1.73006109537 | 1.73006109537 | PASS |
| Prop. 12, small weights | min scan floor clearance | 0.0659740108505 | 0.0659740108505 | PASS |
| Prop. 12, all weights | posterior minus certified gap | 2.20264879873e-06 | 2.20264879873e-06 | PASS |
| Lem. 14(i) | min W monotonicity quotient | 1.4559656732 | 0.805965673203 | PASS |
| Lem. 14(i,ii) | max W operator secant | 1.79731535512 | 5.98387458042 | PASS |
| Lem. 14(ii) | max saddle-map secant | 0.187953532951 | 4.12021378744 | PASS |
| Assump. 15 / Prop. 24 | uniform mu_F | 1.21550756406 | 1.21550756406 | PASS |
| Thm. 16 | max fixed-point residual | 9.41469124882e-13 | 9.99058530875e-10 | PASS |
| Lem. 17 | maximum state-box violation | 0 | 1e-10 | PASS |
| Thm. 18 | gamma / gamma_min | 1.5 | 0.5 | PASS |
| Thm. 18 | min eig Q_gamma | 0.0832744410343 | 0.0832744410343 | PASS |
| Thm. 18 | alpha / alpha_max | 0.5 | 0.5 | PASS |
| Thm. 18 | beta / beta_max | 0.5 | 0.5 | PASS |
| Thm. 18 | tau / tau_max | 0.5 | 0.5 | PASS |
| Thm. 18 | min eig Theta_tau | 1.5323052554e-09 | 1.5323052554e-09 | PASS |
| Thm. 18 | max full error / envelope | 9.72589225199e-06 | 0.999990274108 | PASS |
| Thm. 18 | prefactor c1 | 188508.034799 | 188508.034799 | PASS |
| Thm. 18 | decay rate c2 | 1.5323052554e-09 | 1.5323052554e-09 | PASS |
| Cor. 20 | min envelope minus upper DR gap | 0.000506072819057 | 0.000506072819057 | PASS |
| Assump. 21 | rho / rho_star | 1.05 | 0.00428571428571 | PASS |
| Lem. 22, DKW | event mismatch count | 0 | -0 | PASS |
| Lem. 23(i,ii) | eight population comparison margins | 0.00308104243161 | 0.00308104243161 | PASS |
| Thm. 25 | min fixed-design uniform mu_F | 1.2299166088 | 1.2299166088 | PASS |
| Thm. 25 | archive SNE bound minus gap, all repeats | 0.13745616133 | 0.13745616133 | PASS |
| Thm. 25 | DKW-calibrated full-state trajectory margin | 19.5318608408 | 19.5318608408 | PASS |
| Thm. 26(i) | all-prefix strategic floor surplus in distance | 0.00467124038247 | 0.00467124038247 | PASS |
| Thm. 26(i) | unconstrained population transport box clearance | 0.0280553841783 | 0.0280553841783 | PASS |
| Thm. 26(i,ii) | one minus BR contraction factor | 0.88 | 0.88 | PASS |
| Thm. 26(i) | minimum sampled strategic floor clearance | 0.067612552581 | 0.067612552581 | PASS |
| Market kernel | minimum second eigenvalue of active displacements | 1.51404517505e-05 | 1.51404517505e-05 | PASS |
| Fig. 1 | ode45 / half-step disagreement | 8.92629785584e-07 | 0.000499107370214 | PASS |
| Fig. 1 (dual margin) | minimum dual margin over three paths | 0.0849660653011 | 0.0849660653011 | PASS |
| Fig. 1c | end error of Euclidean / weighted at K=5000 | 253.126070128 | 1.04904699366 | PASS |
| Fig. 1, cold start | terminal offer error | 9.24838868332e-13 | 9.99999075161e-07 | PASS |
| Table 2 | minimum joint-product premium | 7.06182951737e-06 | 7.03182951737e-06 | PASS |
| Fig. 2b | minimum sweep clearance, both box faces | 0.0765330717238 | 0.0765330717238 | PASS |
| Fig. 2b | strategic end-to-end offer response | 0.000250647080954 | 0.000150647080954 | PASS |
| Fig. 2b | smallest adjacent offer decrease | 1.57490403247e-05 | 1.57490403247e-05 | PASS |
| Fig. 2c | min fixed lower minus adapting upper, off calibration | 1.95889464649e-08 | 1.95889464649e-08 | PASS |
| Fig. 2c | fixed offer drift | 1.84297022088e-14 | 9.99981570298e-10 | PASS |
| Thm. 25 (decomposition) | K=10 analytic floor slack | 0.0809839206087 | 0.0809839206087 | PASS |
| Thm. 25 (decomposition) | K=10 empirical floor clearance | 0.0879363137649 | 0.0879363137649 | PASS |
| Thm. 25 (decomposition) | smallest decrease, simultaneous certificate | 0.0602542511099 | 0.0602542511099 | PASS |
| Thm. 25 (decomposition) | smallest decrease, prior DR term | 0.0122709614761 | 0.0122709614761 | PASS |
| Fig. 3b | smallest adjacent median decrease | 8.8520173791e-07 | 8.8520173791e-07 | PASS |
| Fig. 3b | last / first IQR | 0.0286016867831 | 4.33387071936e-05 | PASS |
| Fig. 3c | population separation | 0.0139623582295 | 0.00396235822951 | PASS |
| K=10000 ODE | terminal offer error | 1.13453809579e-12 | 9.99998865462e-07 | PASS |
| Operating budgets | maximum relative RMS discrepancy | 0.0490158779861 | 0.0709841220139 | PASS |
