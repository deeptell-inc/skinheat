| Section | Quantity | String generated from the data (must be printed in main.tex) | Recomputed value | Source | Result |
|---|---|---|---|---|---|
| II C | K=10: dQf below the wide-band value, range in % over L=12..40, kappa=0.03..0.2 | `$27$--$38\%$ below the wide-band value for $K=10$` | 27.4363, 37.9471 | package | OK |
| II C | K=80: largest |deviation| in %, rounded up | `within $7\%$ of it for $K=80$` | 6.26063 | package | OK |
| II C | K=160: dQf above the wide-band value, range in % | `$2$--$9\%$ above it for $K=160$` | 1.79281, 9.04531 | package | OK |
| II C / III B | mesoscopic leads obey the law: max |ln ratio - law| over all 48 cases < 1e-3 (limited by the precision of dQr down to 1e-9) | (statement) | 0.000101227 | package | OK |
| II D | rectification from total currents, kappa=0.3, K=40, L=10,20,40,80 | `$-0.070$, $-0.039$, $-0.019$ and $-0.008$ for $L=10$` | -0.0703241, -0.0388331, -0.0188226, -0.00816167 | package | OK |
| III B | threshold (L-1)/xi for R>0.99 | `(L-1)/\xi>2.65` | 2.64665 | atanh(0.99) | OK |
| III B | R at kappa=0.07J, L=40 | `$\R=0.992$` | 0.991785 | deltaT_rectification.json | OK |
| III B | dQf(kappa=0.07)/dQf(kappa=0) in % | `$45\%$ of its lossless value` | 44.6765 | json + package | OK |
| Fig. 1 caption | same | `still $45\%$ of its $\kappa\to0$ value` | 44.6765 | json + package | OK |
| III B | max |ln ratio - law| over all stored points with predicted ln ratio up to e^48 | `better than $2\times10^{-11}$ in the logarithm up to $\dQ_f/\dQ_r=e^{48}$` | 1.04805e-11 | deltaT_rectification.json | OK |
| III B | stored points beyond e^48: exactly two, at 72 and 96 | (statement) | 71.9428, 96.1253 | json | OK |
| III B | |ln ratio - law| at the point with predicted ln ratio 72 | `to $2\times10^{-6}$ at $e^{72}$` | 1.62501e-06 | json | OK |
| Fig. 1 caption | same bound for the plotted points | `deviation below $2\times10^{-6}$` | 1.62501e-06 | json | OK |
| III B | ranges of L and kappa in Fig. 1(b) | `$L=5$--$160$ and $\kappa=0.003J$--$0.5J$` | 5, 160, 0.00316228, 0.489186 | json | OK |
| IV | no negative asymmetry (kappa=0.1, t2=0.1); allowed only for t2 < 0.3 or as one of 'some cases' | (statement) | 0.760582 | package | OK |
| IV | negative exact asymmetry (kappa=0.1, t2=0.3) occurs only below the band | (statement) | -4, -2.94, -1.43333 | package | OK |
| IV | negative exact asymmetry (kappa=0.1, t2=0.5) occurs only below the band | (statement) | -3.45, -2.79, -1.5 | package | OK |
| IV | no negative asymmetry (kappa=0.2, t2=0.1); allowed only for t2 < 0.3 or as one of 'some cases' | (statement) | 2.83398 | package | OK |
| IV | negative exact asymmetry (kappa=0.2, t2=0.3) occurs only below the band | (statement) | -3.64, -3.33, -1.43333 | package | OK |
| IV | negative exact asymmetry (kappa=0.2, t2=0.5) occurs only below the band | (statement) | -4, -3.53, -1.5 | package | OK |
| IV | no negative asymmetry (kappa=0.3, t2=0.1); allowed only for t2 < 0.3 or as one of 'some cases' | (statement) | 5.716 | package | OK |
| IV | no negative asymmetry (kappa=0.3, t2=0.3); allowed only for t2 < 0.3 or as one of 'some cases' | (statement) | 0.454237 | package | OK |
| IV | negative exact asymmetry (kappa=0.3, t2=0.5) occurs only below the band | (statement) | -4, -3.75, -1.5 | package | OK |
| IV | in-band remainder for t2<=0.3, max over six sets, rounded up to one decimal | `the remainder is below $0.5$ for $t_2\le0.3J$` | 0.474679 | package, L=40, 801 energies in [-4J,4J] | OK |
| IV | largest in-band leading term (rounded to one significant figure) | `ranges up to about $40$` | 38.7784 | package | OK |
| IV | in-band remainder at t2=0.5, max over three kappa | `the remainder reaches $4$` | 4.03886 | package | OK |
| IV | minimum of the leading term over the nine sets | `its minimum over the nine parameter sets is $0.07$` | 0.069661 | package | OK |
| IV | largest negative exact asymmetry | `by up to $2.5$` | 2.49324 | package | OK |
| IV | largest transmission (either direction) where the asymmetry is negative | `both transmissions are below $10^{-27}$` | 3.62839e-28 | package | OK |
| IV | thermal ln ratio kappa=0.2: t2=0 and 0.5 | `$15.65\to8.11$` | 15.6523, 8.10618 | beyond_nn.json nnn | OK |
| IV | smallest R over the sweep, rounded down | `stays above $0.97$` | 0.971319 | beyond_nn.json nnn | OK |
| IV | all thermal ratios with t2>0 lie below the nearest-neighbour value | (statement) | -0.692086 | beyond_nn.json nnn | OK |
| IV | w(eps)=0 for real eps != -2 t2 (five t2, 80 energies each) | (statement) | 2.82716e-16 | package | OK |
| IV | w(-i kappa) = -1 for t2 < J (t2 = 0, 0.3, 0.5, 0.9) and not for t2 = 1.2 | (statement) | -1, -1, -1, -1, 7.0679e-17 | package | OK |
| IV | |G_L1| ~ |beta_2|^L and |G_1L| ~ |beta_3|^-L (kappa=0.2, t2=0.3, eps=0; growth rates between L=40 and 80) | (statement) | -0.00271118, -0.153865, -0.00270504, 0.153859 | package | OK |
| II B | density of a right eigenvector grows as exp(j/xi) (kappa=0.1, L=60; fitted rate vs 1/xi within 2%) | (statement) | 0.0999108, 0.100083 | package | OK |
| V A | MPS propagation at V=0 (L=6, K=4, kappa=0.2, t=30) against the Lyapunov solution: energy and particle currents, upper bounds | `to $2\times10^{-4}J^2$ in the energy currents and to $5\times10^{-4}J$ in the particle currents` | 0.000141334, 0.000422795 | package (as tests/test_tebd_vs_gauss.py) | OK |
| V | no placeholder XXSLOPE... left in the manuscript | (statement) | 0 | main.tex | OK |
| Table I | exact ln ratio at kappa=0.05, L=12, 16, 20 | `$1.1002$, $1.5003$ and $1.9004$` | 1.10023, 1.50031, 1.9004 | raw runs (gauss field) | OK |
| Table I | V=0 calibration, L=12, chi=128: dQf error, dQr error, ln r - exact | `12 & 128 & $-0.9\%$ & $+6.3\%$ & $-0.071$` | -0.00899121, 0.0634979, -0.0705952 | raw runs | OK |
| Table I | V=0 calibration, L=12, chi=192: dQf error, dQr error, ln r - exact | `12 & 192 & $+0.5\%$ & $+2.8\%$ & $-0.022$` | 0.00519817, 0.0278209, -0.0222562 | raw runs | OK |
| Table I | V=0 calibration, L=12, chi=256: dQf error, dQr error, ln r - exact | `12 & 256 & $+0.2\%$ & $+0.9\%$ & $-0.007$` | 0.00178119, 0.00878697, -0.00696898 | raw runs | OK |
| Table I | V=0 calibration, L=16, chi=128: dQf error, dQr error, ln r - exact | `16 & 128 & $-0.4\%$ & $+8.0\%$ & $-0.082$` | -0.00442867, 0.0801386, -0.0815279 | raw runs | OK |
| Table I | V=0 calibration, L=16, chi=192: dQf error, dQr error, ln r - exact | `16 & 192 & $+1.1\%$ & $+5.6\%$ & $-0.043$` | 0.0111066, 0.0558358, -0.0432873 | raw runs | OK |
| Table I | V=0 calibration, L=16, chi=256: dQf error, dQr error, ln r - exact | `16 & 256 & $+0.3\%$ & $+0.1\%$ & $+0.001$` | 0.00252201, 0.00148395, 0.00103599 | raw runs | OK |
| Table I | V=0 calibration, L=20, chi=128: dQf error, dQr error, ln r - exact | `20 & 128 & $-0.5\%$ & $+5.9\%$ & $-0.063$` | -0.00503624, 0.0592525, -0.0626124 | raw runs | OK |
| Table I | V=0 calibration, L=20, chi=192: dQf error, dQr error, ln r - exact | `20 & 192 & $+0.8\%$ & $+2.9\%$ & $-0.020$` | 0.0081601, 0.0287145, -0.0201829 | raw runs | OK |
| Table I | V=0 calibration, L=20, chi=256: dQf error, dQr error, ln r - exact | `20 & 256 & $+0.5\%$ & $-2.5\%$ & $+0.030$` | 0.00472469, -0.0250448, 0.0300773 | raw runs | OK |
| V B | V=0: forward response error, upper bound over all L and chi | `within $1.2\%$` | 0.0111066 | raw runs | OK |
| V B | V=0: reverse response error range at chi=128 | `by $6$--$8\%$ at $\chi=128$` | 0.0634979, 0.0801386, 0.0592525 | raw runs | OK |
| V B | V=0: reverse response error range at chi=192 | `by $3$--$6\%$ at $\chi=192$` | 0.0278209, 0.0558358, 0.0287145 | raw runs | OK |
| V B | V=0: reverse response error at chi=256, upper bound | `within $2.6\%$ of the exact value at $\chi=256$` | 0.00878697, 0.00148395, -0.0250448 | raw runs | OK |
| V B | V=0: ln r - exact at chi=256 | `$-0.007$, $+0.001$ and $+0.030$` | -0.00696898, 0.00103599, 0.0300773 | raw runs | OK |
| V B | halving dt at chi=192, V=2J: max change of dQf, dQr, ln r (upper bounds) | `by at most $1.5\%$, the reverse response by at most $2.3\%$ and the logarithmic ratio by at most $0.027$` | 0.0146078, 0.022657, 0.0268126 | raw runs | OK |
| V B | exact dQr/dQf at L=20 | `at least $0.15$` | 0.149509 | raw runs (gauss field) | OK |
| V C | forward response at V=2J against V=0, chi=256 | `$28.2\%$, $33.6\%$ and $35.4\%$` | -0.281875, -0.335802, -0.353663 | raw runs | OK |
| V C | forward response at V=2J against V=0, chi=192 | `$28.5\%$, $33.4\%$ and $35.6\%$` | -0.284703, -0.333776, -0.356254 | raw runs | OK |
| V C | forward reduction: chi=192 against chi=256, upper bound in percentage points | `within $0.3$ percentage points` | 0.00282741, 0.00202542, 0.00259091 | raw runs | OK |
| V C | forward reduction range over L and chi = 192, 256 | `lowers the forward response by $28$--$36\%$` | -0.284703, -0.281875, -0.333776, -0.335802, -0.356254, -0.353663 | raw runs | OK |
| abstract, I, IX | the same range is printed in the abstract, the introduction and the conclusion | (statement) | 3 | main.tex | OK |
| V C | reverse response at V=2J against the exact V=0 value, chi=256 | `$-1.5\%$, $+1.1\%$ and $-0.6\%$` | -0.0146269, 0.0105941, -0.00607689 | raw runs | OK |
| V C | reverse response at V=2J against the exact V=0 value, chi=192 | `$+1.4\%$, $+4.2\%$ and $+4.9\%$` | 0.0136379, 0.0419096, 0.0494249 | raw runs | OK |
| V C | Delta_V at L=12, 16, 20, chi=128 | `$-0.34$, $-0.32$ and $-0.33$` | -0.335588, -0.319877, -0.33366 | raw runs | OK |
| V C | Delta_V at L=12, 16, 20, chi=192 | `$-0.32$, $-0.39$ and $-0.46$` | -0.321162, -0.392852, -0.460383 | raw runs | OK |
| V C | Delta_V at L=12, 16, 20, chi=256 | `$-0.31$, $-0.42$ and $-0.46$` | -0.307628, -0.41823, -0.455703 | raw runs | OK |
| V C | increments of Delta_V, chi=256 | `$-0.11$ and $-0.04$` | -0.110602, -0.0374727 | raw runs | OK |
| V C | increments of Delta_V, chi=192 | `$-0.07$ and $-0.07$` | -0.0716905, -0.0675313 | raw runs | OK |
| V C | ln r per site at V=2J, L=12-16 (chi=256, 192), L=16-20 (chi=256, 192) | `$0.074$ ($\chi=256$) and $0.077$ ($\chi=192$) per site, and between $L=16$ and $20$ by $0.098$ and $0.089$` | 0.0743717, 0.097913, 0.0768404, 0.0889141 | raw runs | OK |
| V C | exact slope per site at kappa=0.05 | `against $0.100$ per site in the free chain` | 0.100021 | law | OK |
| V B | at L=20 the error of ln r does not decrease monotonically with chi | (statement) | 0.0626124, 0.0201829, 0.0300773 | raw runs | OK |
| V C | mean increment L=12-20 and its deficit against the exact slope (chi=256, 192) | `$0.086$ and $0.083$, which is $14\%$ and $17\%$ below` | 0.0861423, 0.0828773, 0.100021 | raw runs | OK |
| V C | three-point weighted fits at V=2J (estimator of scripts/analyze_t100.py): deficit of the slope, chi=256, 192, 192 with dt=0.025 | `$17\%$ ($\chi=256$), $21\%$ ($\chi=192$) and $19\%$ ($\chi=192$, $dt=0.025/J$)` | 0.166386, 0.210038, 0.187516 | beyond_nn.json slope_t100 | OK |
| V C | chi^2 of the chi=256 fit (one degree of freedom) | `$\chi^2\simeq210$` | 209.651 | beyond_nn.json slope_t100 | OK |
| V C | of the nine V=2J points of the three fits only chi=256, L=12 fails the stationarity test, as stated | (statement) | 1 | beyond_nn.json slope_t100 | OK |
| V C | forward reduction: spread of the six block values within the window, upper bound in percentage points (chi=192, 256) | `vary by at most $0.4$ percentage points` | 0.202908, 0.317873, 0.158352, 0.182637, 0.371914, 0.176943 | raw runs | OK |
| V C | reverse response at V=2J: largest deviation of a block mean from the window average (chi=192, 256) | `by up to $2.2\%$` | 0.00371172, 0.00399121, 0.00943701, 0.00813551, 0.0214703, 0.0154409 | raw runs | OK |
| V C | ln r of the first and last block at chi=256, L=20, V=2J | `from $1.484$ to $1.460$` | 1.48421, 1.47819, 1.47803, 1.47562, 1.47282, 1.45994 | raw runs | OK |
| V C | ln r decreases from block to block at chi=256, L=20, V=2J while the point passes the stationarity test | (statement) | 1.48421, 1.47819, 1.47803, 1.47562, 1.47282, 1.45994 | raw runs | OK |
| V C | fitted slope at chi=128, V=2J against the exact slope | `within $2\%$ of the free value` | 0.0121428 | beyond_nn.json slope_t100 | OK |
| V C | range of the slope deficit over the estimates above | `$14$--$21\%$ below` | 0.138756, 0.1714, 0.166386, 0.210038, 0.187516 | raw runs and slope_t100 | OK |
| abstract, IX | the same range is printed in the abstract and the conclusion | (statement) | 2 | main.tex | OK |
| Table II | L=12: exact, MPS V=0 (192, 256), MPS V=2J (192, 256), Delta_V (192, 256) | `12 & 1.1002 & 1.078 & 1.093 & 0.757 & 0.786 & $-0.32$ & $-0.31$` | 1.10023, 1.07797, 1.09326, 0.756811, 0.785632, -0.321162, -0.307628 | raw runs | OK |
| Table II | L=16: exact, MPS V=0 (192, 256), MPS V=2J (192, 256), Delta_V (192, 256) | `16 & 1.5003 & 1.457 & 1.501 & 1.064 & 1.083 & $-0.39$ & $-0.42$` | 1.50031, 1.45703, 1.50135, 1.06417, 1.08312, -0.392852, -0.41823 | raw runs | OK |
| Table II | L=20: exact, MPS V=0 (192, 256), MPS V=2J (192, 256), Delta_V (192, 256) | `20 & 1.9004 & 1.880 & 1.930 & 1.420 & 1.475 & $-0.46$ & $-0.46$` | 1.9004, 1.88021, 1.93047, 1.41983, 1.47477, -0.460383, -0.455703 | raw runs | OK |
| VI A | sigma >= 0 in all stored configurations | (statement) | -1.75227e-12 | thermal_bulk.json | OK |
| VI A | isothermal sigma at T_b=T_c, mu_b=0 (max over kappa), upper bound | `$\sigma=0$ to $10^{-11}$` | 1.75227e-12 | kappa_Tb | OK |
| VI A | equal temperatures but mu_b != mu give sigma > 0 | (statement) | 0.277925 | package | OK |
| VI A | parameters | `$L=40$, $K=10$ lead modes, $K_b=10$ and $W_b=4J$` | 40, 10, 10, 4 | thermal_bulk.json | OK |
| VI B | spread of ln ratio over T_b for kappa <= 0.2 | `varies by less than $10^{-5}$ over $T_b=0.25J$--$2J$ for $\kappa\le0.2J$` | 8.85148e-06 | kappa_Tb | OK |
| VI B | T_b values are 0.25, 0.5, 1, 2 | (statement) | 0.25, 0.5, 1, 2 | kappa_Tb | OK |
| VI B | spread of ln ratio over mu_b = 0..-30 at kappa=0.2 | `less than $5\times10^{-5}$ over $\mu_b=0$ to $-30J$` | 4.32964e-05 | mu_sweep | OK |
| VI B | largest |dQr| for kappa >= 0.3 | `is below $10^{-11}J^2$` | 2.86252e-12 | kappa_Tb | OK |
| VI B | the five discretisations stored are (10,4), (10,6), (20,4), (20,6), (40,6) | (statement) | 5 | discretisation | OK |
| VI B | ln ratio for the five discretisations and for the Lindblad loss | `=14.23$, $14.48$, $14.68$, $14.68$ and $14.95$ for $(K_b,W_b/J)=(10,4)$, $(10,6)$, $(20,4)$, $(20,6)$ and $(40,6)$, against $15.65$` | 14.2317, 14.4754, 14.6754, 14.6816, 14.9461, 15.6523 | discretisation | OK |
| VI B | ripple of the loss rate for damping = spacing: 2 exp(-pi) in % | `about $\pm9\%$` | 8.64278 | sum of Lorentzians of width equal to their spacing | OK |
| VI B | numerical ripple at K_b=160: kappa_eff/kappa within 1 +- 0.10 and not within 1 +- 0.05 | (statement) | 0.912936, 1.08634 | direct sum | OK |
| VI C | kappa values are 0.05, 0.1, 0.2, 0.3, 0.5 | (statement) | 0.05, 0.1, 0.2, 0.3, 0.5 | kappa_Tb | OK |
| VI C | Eq. (cost): sigma_f = (1/Tc-1/Th)(dQf+Q_B), max residual < 1e-10 | (statement) | 8.36886e-13 | kappa_Tb | OK |
| VI C | isothermal currents vanish (max |E_alpha| < 1e-10) | (statement) | 8.23566e-13 | kappa_Tb | OK |
| VI C | sigma_f | `$\sigma_f=0.042$, $0.044$, $0.047$, $0.049$ and $0.052\,J$` | 0.0424267, 0.0440118, 0.0465944, 0.0487161, 0.052032 | kappa_Tb | OK |
| VI C | dQf (1e-2) | `$\dQ_f=1.64$, $1.11$, $0.66$, $0.47$ and $0.29\times10^{-2}J^2$` | 0.0163722, 0.0110824, 0.00661897, 0.00467051, 0.00287267 | kappa_Tb | OK |
| VI C | Q_B at the smallest and largest kappa | `$Q_B$ grows from $0.026$ to $0.049\,J^2$` | 0.0260545, 0.0491593 | kappa_Tb | OK |
| VI C | sigma_f/dQf | `$2.6$, $4.0$, $7.0$, $10.4$ and $18.1\,J^{-1}$` | 2.59138, 3.97132, 7.03953, 10.4306, 18.1127 | kappa_Tb | OK |
| VI C | lossless value 1/Tc - 1/Th | `$1/T_c-1/T_h=1\,J^{-1}$` | 1 | params | OK |
| VI C | Q_B/(dQf kappa), range | `$Q_B/\dQ_f=(30$--$34)\,\kappa/J$ at $L=40$` | 29.7132, 34.2255 | kappa_Tb | OK |
| VI C | mu_b values are 0, -0.5, -1, -2, -4, -30 | (statement) | 0, -0.5, -1, -2, -4, -30 | mu_sweep | OK |
| VI C | sigma_f over the mu_b sweep | `$\sigma_f=0.047$, $0.12$, $0.34$, $1.15$, $3.2$ and $25.5\,J$` | 0.0465944, 0.12141, 0.343096, 1.14981, 3.17857, 25.5401 | mu_sweep | OK |
| VI C | mean filling over the mu_b sweep | `$0.50$, $0.44$, $0.38$, $0.25$, $0.12$ and $0.10$ for the same ratio` | 0.5, 0.439658, 0.377065, 0.251783, 0.118403, 0.100873 | mu_sweep | OK |
| Fig. 4(b) caption | sigma_f(mu_b=-30)/sigma_f(0), one significant figure | `about $500$ times` | 548.136 | mu_sweep | OK |
| Fig. 4(b) caption | ln ratio | `($\ln=14.23$)` | 14.2317 | mu_sweep | OK |
| VI D | mirror identity, clean chain | `agree to $10^{-13}J$ for the clean chain` | 1.43496e-14 | package | OK |
| VI D | G_11 = G_LL with t2 up to 0.5 | `$G_{11}=G_{LL}$ holds to $10^{-15}$ for $t_2\le0.5J$` | 3.51083e-16 | package | OK |
| VI D | identity broken by on-site disorder W_d=J: min, max, median over twelve samples; sigma_f | `between $9\times10^{-5}J$ and $3\times10^{-3}J$ over twelve samples (median $9\times10^{-4}J$, for $\sigma_f=0.037J$)` | 8.80299e-05, 0.00282155, 0.000896013, 0.0369231 | package, seeds 0-11 | OK |
| VI D | mirror-symmetric disorder | `Mirror-symmetric disorder restores it ($10^{-12}J$)` | 1.74069e-13 | package | OK |
| VII A | R for kappa = 0.05, 0.1, 0.2 (mean over all W_d) | `$\R=0.9604$, $0.9992$ and $1.0000$` | 0.960351, 0.999186, 1 | disorder.json onsite | OK |
| VII A | largest deviation of ln ratio from the law over all samples | `sample independent to $10^{-14}$` | 7.10543e-15 | onsite | OK |
| VII A | median dQf (1e-2) at kappa=0.1 | `$1.62$, $1.26$, $0.61$, $0.051$, $0.0014$ and $0.000016\times10^{-2}J^2$` | 1.62122, 1.25618, 0.608795, 0.0514788, 0.00139759, 1.64411e-05 | onsite | OK |
| VII A | largest stored W_d with median dQf >= 1e-3 for all three kappa | `$W_d\lesssim1.5J$` | 1.5 | onsite | OK |
| Table III | forward decay rates, kappa=0.0 | `$\kappa=0$ & 0.006 & 0.020 & 0.055` | 0.00619909, 0.0198032, 0.055182 | disorder.json Ldep | OK |
| Table III | forward decay rates, kappa=0.05 | `$\kappa=0.05J$ & 0.017 & 0.034 & 0.090` | 0.0170733, 0.0335722, 0.090052 | disorder.json Ldep | OK |
| Table III | forward decay rates, kappa=0.2 | `$\kappa=0.2J$ & 0.027 & 0.044 & 0.107` | 0.0270276, 0.0440271, 0.107179 | disorder.json Ldep | OK |
| VII A | excess of the combined rate over loss + Anderson, in % | `within $2\%$ for $W_d=0.5J$ and within $11\%$ for $W_d=J$; for $W_d=2J$ the combined rate exceeds their sum by $37$--$40\%$` | 1.48656, -1.69128, 10.3358, 7.13045, 36.8444, 40.1478 | Ldep + package | OK |
| VII B | sum rule: largest deviation over all samples; number of samples (9 sets of 100) | `verified to $3\times10^{-14}$ on $900$ random samples` | 2.13163e-14 | disorder.json bond; scripts/run_disorder.py | OK |
| VII B | kappa spread: means and clean values | `($3.75$, $7.85$ and $15.83$ against the clean $3.80$, $7.81$ and $15.81$` | 3.75348, 7.85145, 15.8256 | bond | OK |
| VII B | kappa spread: standard deviations | `with standard deviations $0.43$, $0.55$ and $0.88$` | 0.42545, 0.548987, 0.875643 | bond | OK |
| VII B | phase spread at L=40 | `($6.56$ against $7.81\times0.84=6.57$` | 6.56056 | bond | OK |
| VII B | phase spread: standard deviations | `with standard deviations $0.13$--$0.25$` | 0.127619, 0.190269, 0.245574 | bond | OK |
| VII B | random chirality: means | `The means are $-0.07$, $-0.04$ and $0.16$` | -0.0720601, -0.03603, 0.164137 | bond | OK |
| VII B | random chirality: standard deviations | `the standard deviations $0.91$, $1.34$ and $1.77$` | 0.910933, 1.34347, 1.7661 | bond | OK |
| VII C | t2=0.3, kappa=0.2 with on-site disorder | `=10.12\pm0.11$, $9.71\pm0.19$ and $9.42\pm0.30$` | 10.1245, 9.70648, 9.42348 | disorder.json nnn | OK |
| VII C | clean value | `clean value $10.31$` | 10.3127 | nnn | OK |
| VIII | thermal ln ratio with explicit auxiliary modes, % of the law, Gamma_a = 20J, 10J, 4J, J (kappa=0.1, L=28) | `$99\%$ of the value of Eq.~(\ref{eq:law}) for $\Gamma_a=20J$, $96\%$ for $\Gamma_a=10J$, $75\%$ for $\Gamma_a=4J$ and $17\%$ for $\Gamma_a=J$` | 98.9923, 95.8921, 75.4331, 16.5606 | package (explicit auxiliary modes) | OK |
| VIII | the printed coupling gives the direction of Eq. (1): ln T_RL/T_LR > 0 at eps=0 | (statement) | 5.40451 | package | OK |
| Table IV | L needed for R>0.99 at kappa/J = 0.2 and 0.05 | `$L$ for $\R>0.99$ & 15--54` | 15, 54 | law | OK |
| VIII / Table IV | g/2pi = sqrt(kappa Gamma_a/4) in MHz for kappa/2pi = 0.5, 2 MHz and Gamma_a/2pi = 200 MHz | `$g/2\pi$ & 5--10 MHz` | 5, 10 | arithmetic | OK |
| VIII | same in the text | `$g=2\pi\times5$--$10$~MHz gives $\kappa=2\pi\times0.5$--$2$~MHz` | 5, 10 | arithmetic | OK |
| VIII | kappa/2pi (Hz) for J/2pi = 0.5 kHz and kappa/J = 0.05, 0.2 | `$\kappa=2\pi\times25$--$100$~Hz` | 25, 100 | arithmetic | OK |
| VIII | L at kappa/J=0.2 | `$L\simeq15$ sites at $\kappa/J=0.2$` | 15 | law | OK |

138 rows, 0 failed.
