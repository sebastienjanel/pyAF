# Models and formulas of pyAF

Formulas used for each computation, with their references.

Notation: $F$ force, $\delta$ indentation, $E$ Young's modulus, $\nu$ Poisson ratio, $R$ tip radius, $\theta$ half-angle of the tip, $z$ piezo height, $d$ deflection, $k$ spring constant, $k_BT$ thermal energy.

## 1. Force curves

$$\delta = (z - z_0) - (d - d_0), \qquad F = k (d - d_0)$$

$(z_0, d_0)$ is the point of contact. The baseline is a straight line fitted on the non-contact part and subtracted.

Optional corrections, before the computations:

- **Smoothing**: Savitzky-Golay filter [1], a polynomial of the chosen order fitted on a sliding window of the chosen width (points). *Uniform SG*: one kernel for equally spaced points; otherwise a kernel for each window, with the real spacing of the heights.
- **Tilt** (deflection varying linearly with $z$ out of contact, from the instrument): a line $a z + b$ subtracted from the approach and the retraction, fitted on the approach or on the retraction.
  - *Limits*: $a$, $b$ fitted on each curve between two heights.
  - *Auto* (default): the baseline of each curve is found without limits. For each first part of the curve (cumulative sums), a line is fitted and compared with the mean of its last points; the baseline ends where they depart from it by more than 4 times their noise (contact, adhesion, events). The noise is measured at the scale of these means, from the second differences of the means of successive windows (insensitive to the tilt, and including the slow noise and the steps of the digitizer). A baseline shorter than 30 % of the curve is searched again after its end (noise of the turnaround of the piezo), and kept if it is longer and not shifted towards the contact. The slope $a$ is the same for the whole file (the tilt comes from the instrument): the median of the slopes of the baselines, weighted by their number of points times the square of their height range (their precision), so that short baselines barely count. The offset $b$ of each curve is the median of $d - a z$ on its baseline. The curves with a baseline shorter than 20 points, or a slope further than 5 × 1.4826 MAD from the slope of the file, are reported.

## 2. Point of contact

- **Detected**: last point of the curve below the baseline shifted by a threshold (residual noise of the baseline fit × a multiplier, 5 by default). The baseline can be fitted again just before the contact.
- **Fitted**: for a model $F = E g(\delta - \delta_0)$, $E$ has a closed form for each $\delta_0$:

$$E(\delta_0) = \frac{\sum F g}{\sum g^2}$$

The $\delta_0$ with the lowest error is searched on a grid, then refined (golden section). If the fit fails, the detected point is kept ("fixed point of contact").

## 3. Elasticity: contact models

**Paraboloid** (Hertz [2]), for $\delta \ll R$:

$$F = \frac{4}{3}\frac{E}{1-\nu^2}\sqrt{R} \delta^{3/2}$$

**Cone** (Sneddon [3]):

$$F = \frac{2}{\pi}\frac{E}{1-\nu^2}\tan\theta \delta^2$$

**Four-sided pyramid** (Barber & Billings [4], Rico et al. [5]), general form for $n$ sides with $n = 4$:

$$F = \frac{2\tan\theta}{n\sin(\pi/n)}\frac{E}{1-\nu^2} \delta^2 = \frac{1}{\sqrt{2}}\frac{E}{1-\nu^2}\tan\theta \delta^2$$

Within 6 % of the solution of Bilodeau [6, 7], $C = 1.4906/2 = 0.7453$ instead of $1/\sqrt{2} = 0.7071$ (value given in [20]), see also section 8.

**Flat punch** (Sneddon [3]):

$$F = 2R\frac{E}{1-\nu^2} \delta$$

**Sphere** (Sneddon [3]), with $a$ the contact radius:

$$\delta = \frac{a}{2}\ln\frac{R+a}{R-a}, \qquad F = \frac{E}{2(1-\nu^2)}\left[(a^2+R^2)\ln\frac{R+a}{R-a} - 2aR\right]$$

Valid up to $a \to R$, an indentation of about $14R$: the pixels indented deeper are reported at the end of the computation.

**Blunted pyramid** (Rico et al. [5], as written in [7]) and **blunted cone** (Briscoe et al. [8]; $c = 1$): paraboloid apex tangent to the faces at $b$.

$$c = \frac{n}{\pi}\sin\frac{\pi}{n}, \qquad b = \frac{cR}{\tan\theta}$$

For $a \le b$, Hertz. For $a > b$, $a$ is given by

$$\delta - \frac{ca}{\tan\theta}\left(\frac{\pi}{2} - \arcsin\frac{b}{a}\right) + \frac{a}{R}\left(\sqrt{a^2-b^2} - a\right) = 0$$

$$F = \frac{2E}{1-\nu^2}\left[\delta a - \frac{ca^2}{2\tan\theta}\left(\frac{\pi}{2} - \arcsin\frac{b}{a}\right) - \frac{a^3}{3R} + \sqrt{a^2-b^2}\left(\frac{cb}{2\tan\theta} + \frac{a^2-b^2}{3R}\right)\right]$$

**Needle** (Garcia & Garcia [9], eq. 18): flat punch capped with a cone, with $\delta_c = \pi R/(2\tan\theta)$:

$$F = \frac{2}{\pi}\frac{E}{1-\nu^2}\tan\theta \delta^2 \quad (\delta \le \delta_c), \qquad F = \frac{2}{\pi}\frac{E}{1-\nu^2}\tan\theta \delta_c^2 + 2R\frac{E}{1-\nu^2}(\delta-\delta_c) \quad (\delta > \delta_c)$$

**Nanowire** (Garcia & Garcia [9], eq. 17): flat punch capped with a hemisphere:

$$F = \frac{4}{3}\frac{E}{1-\nu^2}\sqrt{R} \delta^{3/2} \quad (\delta \le R), \qquad F = \frac{4}{3}\frac{E}{1-\nu^2}R^2 + 2R\frac{E}{1-\nu^2}(\delta-R) \quad (\delta > R)$$

**Thin shell** (Reissner [10]; Calò et al. [11]; Vorselen et al. [12]): point load on a shell of radius $R$ (the vesicle) and thickness $h$:

$$F = \frac{4Eh^2}{R\sqrt{3(1-\nu^2)}} \delta$$

## 4. Stiffness tomography (Slope)

Stiffness tomography (Roduit et al. [13], as used in Janel et al. [14]): slope $dF/d\delta$ of each segment of the force curve, by a linear fit, in N/m, without contact model.

## 5. Bottom effect correction

Garcia & Garcia [9], eqs. 12, 14 and 16 to 18, sample bonded to a rigid support of height $h$:

$$F = E g(\delta) \varphi(\chi)$$

- Paraboloid, $\chi = \sqrt{R\delta}/h$: $\varphi = 1 + 1.133\chi + 1.497\chi^2 + 1.469\chi^3 + 0.755\chi^4$
- Cone and pyramid, $\chi = \delta\tan\theta/h$: $\varphi = 1 + 0.721\chi + 0.650\chi^2 + 0.491\chi^3 + 0.225\chi^4$
- Flat punch, $\chi = R/h$: $\varphi = 1 + 1.133\chi + 1.283\chi^2 + 0.598\chi^3 - 0.291\chi^4$

**Nanowire** (eq. 17) and **needle** (eq. 18): the correction of the cap is applied up to the critical indentation $\delta_c$, where the contact radius reaches $R$, then the correction of the flat punch of radius $R$, with $\chi = R/h$ (constant).

Nanowire, paraboloid cap, $\delta_c = R$:

$$F = E g_{\text{par}}(\delta) \varphi_{\text{par}}(\delta) \quad (\delta \le R)$$

$$F = E g_{\text{par}}(R) \varphi_{\text{par}}(R) + 2R\frac{E}{1-\nu^2}(\delta - R) \varphi_{\text{punch}} \quad (\delta > R)$$

Needle, conical cap, $\delta_c = \pi R/(2\tan\theta)$:

$$F = E g_{\text{cone}}(\delta) \varphi_{\text{cone}}(\delta) \quad (\delta \le \delta_c)$$

$$F = E g_{\text{cone}}(\delta_c) \varphi_{\text{cone}}(\delta_c) + 2R\frac{E}{1-\nu^2}(\delta - \delta_c) \varphi_{\text{punch}} \quad (\delta > \delta_c)$$

$g_{\text{par}}$ and $g_{\text{cone}}$ are the force per unit modulus of the paraboloid and of the cone (section 3), and $\varphi_{\text{par}}$, $\varphi_{\text{cone}}$ and $\varphi_{\text{punch}}$ the polynomials above. The force is continuous at $\delta_c$, but not its slope. The influence of the support is small for thin tips: $\varphi_{\text{punch}} = 1.011$ for $R = 50$ nm and $h = 5$ µm.

The polynomials are expansions in the ratio of the contact radius to the height, and become unreliable when this ratio approaches 1.

The elasticity and the point of contact are fitted again with $\varphi$ in the model. The height is entered by hand, or is the topography above the plane of a substrate ROI. In this case the pixels lower than the *Noise floor* (0 by default) are not corrected.

## 6. Brush model

Sokolov et al. [15], Iyer et al. [16]. The cell body is fitted above a percentage of the maximum force (paraboloid or sphere), giving $E$ and the surface position $\delta_s$. The distance between the probe and the body is

$$h = \delta_s + \delta_{\text{body}}(F) - \delta$$

The brush force is fitted for $0.1 < h/L < 0.8$ (linear fit of $\ln F$ against $h$, iterated):

$$F = 100 k_BT R N^{3/2}L \exp\left(-\frac{2\pi h}{L}\right)$$

$L$ is the brush length and $N$ the grafting density. The prefactor is the one of Makarova et al. [17]; Guz et al. [18] use 50. No length is given for $R^2 < 0.8$. Only the forces above 5 times the noise of the baseline are fitted.

## 7. Viscoelasticity: Ting fit

Power-law relaxation modulus (Tejedor & Garcia [22], eq. 12), $t_0 = 1$ s, with fluidity $\beta$ and $\Gamma$ the gamma function:

$$E(t) = \frac{E_0}{\Gamma(1-\beta)}\left(\frac{t}{t_0}\right)^{-\beta}, \qquad E^*(\omega) = E_0 (i\omega t_0)^\beta, \qquad \tan\delta_{\text{loss}} = \tan\frac{\pi\beta}{2}$$

$E_0$ depends on the definition of the power law, so values cannot be compared directly between papers: Garcia et al. [31] use $E_0 (t/t_0)^{-\beta}$ (so $E_0$ here is theirs multiplied by $\Gamma(1-\beta)$: 7 % for $\beta = 0.1$, 16 % for 0.2, 30 % for 0.3), and Efremov et al. [19] use $E_0 (1 + t/t')^{-\beta}$ with a small $t'$ (instantaneous modulus).

Ting's solution [21], with $F = C E \delta^n$ for an elastic sample and $U = \delta^n$:

$$F(t) = C\int_0^{t} E(t-t')\frac{dU}{dt'} dt' \quad \text{(approach)}, \qquad F(t) = C\int_0^{t_1(t)} E(t-t')\frac{dU}{dt'} dt' \quad \text{(retraction)}$$

$$\int_{t_1}^{t} E(t-t')\frac{d\delta}{dt'} dt' = 0$$

At constant velocities $v_t$ and $v_r$, with $B$ the beta function and ${}_2F_1$ the hypergeometric function, $t_m$ the end of the approach:

$$F = \frac{C E_0}{\Gamma(1-\beta)} t_0^\beta v_t^n n B(n, 1-\beta) t^{n-\beta} \quad \text{(approach)}$$

$$F = \frac{C E_0}{\Gamma(1-\beta)} t_0^\beta v_t^n t_1^n t^{-\beta} {}_2F_1\left(\beta, n; n+1; \frac{t_1}{t}\right), \quad t_1 = t - \left(1+\frac{v_r}{v_t}\right)^{1/(1-\beta)}(t-t_m) \quad \text{(retraction)}$$

Otherwise the integrals are computed on the measured indentation. With the bottom effect correction, $U$ is multiplied by $\varphi$ (Garcia et al. [31], Tejedor & Garcia [22]). The fit routine follows TingFit of PyFMRheo [23]. Four parameters are fitted: $E_0$, $\beta$ (between 0.01 and 0.99), the time of contact, and an offset of the force (within 100 pN of the baseline). With *Correct viscous drag* (default), the offset between the baselines of the retraction and of the approach is removed before the fit.

**Status of the tips.** The theory is for axisymmetric tips (Efremov et al. [19]); the pyramid is therefore an approximation. "Published" means found in the references above, and other papers may exist.

| Tip | Ting fit | Ting fit with bottom effect correction |
|---|---|---|
| Paraboloid | Published [19] | Discussed: [19] uses another correction, [31] questions it |
| Cone | Published [22, 31] | Published [22, 31] |
| Four-sided pyramid | Not found, theory only | Not found, cone factors |
| Flat punch | Not found, theory only | Not found, theory only |
| Sphere, blunted cone, blunted pyramid | Not found, theory only | Not available |
| Needle, nanowire, thin shell, slope | Not available | Not available |

## 8. Microrheology

Alcaraz et al. [24], PyFMRheo [23]. With $H(f) = F(f)/\delta(f)$, by FFT or sine fit, optionally corrected with a piezo characterization, and the contact model linearized around the working indentation $\delta_0$:

$$G^*(f) = G'(f) + iG''(f) = \frac{H(f) - i 2\pi f b(0)}{2(1+\nu) g'(\delta_0)}$$

For a paraboloid:

$$G^*(f) = \frac{1-\nu}{4\sqrt{R\delta_0}}\left[H(f) - i 2\pi f b(0)\right]$$

Viscous drag (Alcaraz et al. [25]), measured above the surface at several heights and extrapolated to the surface:

$$b(h) = \frac{\mathrm{Im}(F/\delta)}{2\pi f}, \qquad b(h) = \frac{6\pi\eta a_{\text{eff}}^2}{h + h_{\text{eff}}}, \qquad b(0) = \frac{6\pi\eta a_{\text{eff}}^2}{h_{\text{eff}}}$$

For the four-sided pyramid, Alcaraz et al. [24] use $F = \frac{3E\tan\theta}{4(1-\nu^2)}\delta^2$ (their eq. 1) and $G^* = \frac{1-\nu}{3\delta_0\tan\theta}\left[H - i2\pi f b(0)\right]$ (their eq. 6). pyAF uses the coefficient of section 3, $1/\sqrt{2}$ instead of $3/4$, which gives moduli about 6 % higher.

**Available tips.** The formula above applies to any contact model with a slope $g'$. Published: pyramid [24], paraboloid (Hertz, with beads) [42]. Blunted pyramid: same Rico expressions and numerical linearization as Ding & Kumar [32], who use $b = R\cos\theta$ where pyAF uses $b = cR/\tan\theta$; not validated on data in [32]. Cone, flat punch, sphere (exact) and blunted cone: theory only. Not available: needle and nanowire (no published use found, and penetration and friction along their side are not in the model), thin shell, slope. The bottom effect correction is not applied.

**Curves and frequencies left out.** No value is given for a curve with a working indentation below 10 nm (failed detection of the point of contact), nor at a frequency where the amplitude of the indentation is above 80 % of the working indentation (the tip leaves the sample).

## 9. Adhesion

Both are measured from the line through the two jumps of contact of the retract curve:

- **Work of detachment**: area between this line and the curve (trapezes).
- **Detachment force**: largest distance between this line and the curve.

A curve whose jumps of contact are not found has no value (not 0, which is a curve without adhesion).

## 10. Unbinding events

- **Kernel**: convolution of the curve with a step kernel, normalized on the noise, with an optional adaptive threshold (a Savitzky-Golay smoothing of the convolution is subtracted).
- **MSF**: in a sliding window, comparison of a step fit and of a single line: the difference of their residuals, multiplied by the height of the step and normalized.
- **Force of an event**: $|y_1 - y_2|$, the fit through the step crossing the linear fits on each side.
- **Loading rate**: $r = \frac{dF}{dz} v$, slope of the loading just before the rupture (surface side of the event), over a fraction of the force of the event; $v$ is the retraction speed.
- **Slope filter**: slope of the linear fit on the far side of the event (after the rupture, as the curve is stored from the far end to the surface).
- **Bonds and tethers**: the slope $s$ of a linear fit before the rupture (surface side, over the event fit size, without the points of the neighbouring events) is compared with the slope $s_0$ of the baseline (fit on the far side of the last event: free cantilever), with their standard errors $\sigma$, $\sigma_0$. A tether pulls with a constant force: $|s - s_0| \le 3\sqrt{\sigma^2 + \sigma_0^2}$. Otherwise the event is a bond, loaded before its rupture (also in the middle of a loading). The tilt of the baseline and the hydrodynamic drag are the same in both fits and cancel in the difference. With the same slopes, the event is a tether only if the fits are precise enough to see a rise of half the step over the window ($3\sqrt{\sigma^2 + \sigma_0^2}\,w \le F/2$, $w$ the width of the fits); otherwise, or if a fit has fewer than 5 points, it is undetermined. The standard error of a slope is $\sigma = \sqrt{\frac{\sum e_i^2}{(n-2)\sum (x_i - \bar{x})^2}\frac{1+\rho}{1-\rho}}$, with the residuals $e_i$ and their lag-1 correlation $\rho$ (the noise of the curves is correlated). The **Tethers** filter keeps the last event of the curve, the farthest from the surface, if it is a tether: the last step is a single tether, an earlier step can be two tethers breaking together.

## 11. Dynamic force spectroscopy

See Mesbah et al. [26]. All models are fitted on median forces. The events whose loading rate could not be fitted ($r \le 0$) are not used, with both methods (medians per file, or bins).

**Bell-Evans** (Evans & Ritchie [27]):

$$F = \frac{k_BT}{x}\ln\left(1 + \ln 2 \frac{r x}{k_BT k_{\text{off}}}\right)$$

**Dudko-Hummer-Szabo** [28], $\nu = 1/2$ (cusp) or $2/3$ (linear-cubic):

$$F = \frac{\Delta G}{\nu x}\left(1 - \left[1 - \frac{k_BT}{\Delta G}\ln\left(1 + \ln 2 \frac{r x}{k_BT k_{\text{off}}}\right)\right]^{\nu}\right)$$

**Friddle-Noy-De Yoreo** [29], with rebinding:

$$F = f_{eq} + \frac{k_BT}{x}\ln\left(1 + \ln 2 \frac{r x}{k(f_{eq}) k_BT}\right), \quad k(f_{eq}) = k_{\text{off}} e^{f_{eq}x/k_BT}, \quad f_{eq} = \sqrt{2k_c\Delta G_{bu}}$$

The original formulas give the most probable force (Bell-Evans) or the mean force (Dudko-Hummer-Szabo, Friddle-Noy-De Yoreo). pyAF fits median forces, less affected by multiple bonds and nonspecific adhesions, so it uses the corresponding expression, with $\ln 2$.

**Tethers** (DFS window, type Tethers): the force $f$ of the membrane tethers (last event of the curves classified as tethers, median per file or replicate) against the retraction speed $v$ (on a plateau of force the cantilever does not bend, the tether grows at the speed of the piezo).

- **Hochmuth** [39], small speeds: $f = f_0 + 2\pi\eta_{\text{eff}} v$, with the effective viscosity $\eta_{\text{eff}}$ (membrane and its friction on the cytoskeleton).
- **Brochard-Wyart** [40], larger speeds: $f^3 - f f_0^2 = a v$ ($f \propto v^{1/3}$ at large speeds); $a$ depends on the bending rigidity and on the viscosity.
- With the bending rigidity $\kappa$ given by the user, the static force $f_0 = 2\pi\sqrt{2\kappa\sigma}$ (Derényi et al. [41]) gives the tension $\sigma = f_0^2/(8\pi^2\kappa)$ and the radius of the tethers $R = 2\pi\kappa/f_0$.

## 12. Breakthrough of lipid bilayers

See Gumí-Audenis & Giannotti [30]. A breakthrough is a jump of the separation $z - d$ above its local trend, larger than a minimum thickness and $n_\sigma$ times the noise, with a drop of the force of at least 0.05 nN and twice the noise. $F_b$ is the force just before the jump, and the thickness is the size of the jump.

## 13. Plant cells: wall modulus and turgor pressure

The cell is a thin pressurized shell of wall thickness $t$ (Yamasaki et al. [33], Beauzamy et al. [34]), with $c = \sqrt{3(1-\nu^2)}$.

**Apparent stiffness** $k_{as}$, the slope of the force at large indentation, mean of the approach and of the retraction:

- **Derivative** (Yamasaki [33], eq. 16): $dF/d\delta$ (Savitzky-Golay filter) fitted with $k = k_{as}\left(1 - e^{-\alpha(\delta - \beta)}\right)$, $k = 0$ before $\beta$. The curve is fitted from 500 nm before the point of contact of the elasticity (negative indentation): $\beta$ is free to be before this point, which is late for this model and moves with the range of the Hertz fit, so $k_{as}$ depends little on that range. The last 3 % of the indentation are not fitted (the filter is not reliable where the piezo turns back). $R^2$ is computed after $\beta$ only (the flat part without contact would raise it).
- **Force range** (Beauzamy [34]): slope of a linear fit of the force between 75 and 100 % of its maximum.

**Cell geometry**, from the ROI of the cell on the zero-force topography (piezo height before the elasticity):

- The ROI gives the cell, its centre and its axes (principal axes of its pixels). The size and the curvatures are measured on the topography, so that they do not depend on how the ROI is drawn, as long as it covers the top of the cell.
- Half-lengths $L$: from the centre to the walls along each axis (mean of the two directions). A wall is the bottom of the groove between the cells: the first minimum of the height profile along the axis, after removing the tilt of the cell at its centre, followed by a rise of 20 nm, or 4 times the noise of the heights if larger (noise from the third differences along the lines, robust: 0 on the curvature of the cells), refined between the pixels by a parabola. On the major axis, the groove must also have a local depth (mean height 2 pixels away on both sides, minus the bottom: the tilt does not count) of at least 20 % of the shallowest groove of the minor axis, else a mere change of slope of a long cell would be taken for a wall. If no groove is found this way, the heights are searched without removing the tilt (far from the centre, its slope can hide a groove). Groups of 1 or 2 missing pixels are filled with the mean of their neighbours, for this search and for the height profiles (not for the curvatures). Where no groove is found (edge of the map, isolated cell), the edge of the ROI is used. The axes are drawn from wall to wall on the map of the ROI manager.
- Curvatures: the height of the centre of the cell (pixels of the map in the ellipse of 0.7 $L$ around the centre, not only those of the ROI, without the flanks of the grooves) is fitted with a quadratic surface, and $\kappa_{\text{major}}$, $\kappa_{\text{minor}}$ are its normal curvatures along the axes at each curve (positive for a dome), with
$$\kappa_M = \frac{\kappa_{\text{major}} + \kappa_{\text{minor}}}{2}, \qquad \kappa_G = \kappa_{\text{major}}\kappa_{\text{minor}}$$
- Structural factor (Yamasaki [33], eq. 15), $f = 1$ for a sphere, $3/4$ for a cylinder, with $r = \kappa_G/\kappa_M^2$:
$$f = \frac{2 + \left(\sqrt{1-r} - 1\right)/r}{\sqrt{1-r} + 1}$$

**Yamasaki** [33] (eqs. 9 to 11 and 2): wall strain along each axis, and modulus, pressure and dimensionless pressure $\tau$:

$$\varepsilon = 2\left(\frac{\arcsin(L\kappa)}{L\kappa} - 1\right), \qquad \Sigma\varepsilon = \varepsilon_{\text{major}} + \varepsilon_{\text{minor}}$$

The strain is $2(Q - 2L)/2L$ for a wall of length $Q$ and chord $2L$, flat at zero pressure: a circular arc of the curvature at the curve (eq. 9, *Circular arcs*), or, with *Height profile* (Compute tab), the length of the height profile between the two walls of each axis, with its chord in 3D (no assumption on the shape of the wall). The pixels round the bottoms of the grooves, so the profile underestimates the strain with large pixels (caps of spheres of 30 µm: −7 % with pixels of 1 µm, −17 % with 2 µm). Both are shown in Cell geometry, and $\Sigma\varepsilon$ used is a map of the results. The factor 2 makes $\sigma = Et(e_{\text{major}} + e_{\text{minor}})$, $e = (Q - 2L)/2L$: the mean of the two stresses of the biaxial Hooke law at $\nu = 0.5$.

$$E = \frac{k_{as}}{\pi t \Sigma\varepsilon}\ln\frac{\Sigma\varepsilon c}{t\kappa_M}, \qquad P = \frac{k_{as}\kappa_M}{\pi f}\ln\frac{\Sigma\varepsilon c}{t\kappa_M}, \qquad \tau = \frac{\Sigma\varepsilon c}{2t\kappa_M}$$

**Beauzamy** [34] (eq. 1): pressure from the modulus $E$ of the elasticity of the curve (section 3, paraboloid for Hertz as in [34]). With $u = \frac{Pfc}{Et^2\kappa_M^2} = 2\tau$,

$$\frac{u}{\ln u} = \frac{k_{as}c}{\pi E t^2\kappa_M}$$

solved with the Lambert function on the branch $u > e$ (large pressures).

The curves with $\tau < 5$ are reported (outside the condition $\tau \gg 1$ of the model, less reliable). No value is given (NaN) on a saddle or a flat wall ($\kappa_M \le 0$), if $L\kappa$ is not in $]0, 1]$, or without solution ($\ln$ argument $\le 1$, or right-hand side $\le e$). A single curve belongs to the map recorded at its place; with several maps at the same place (e.g. before and after a plasmolysis), to the last one recorded before the curve, else to the closest one after it. The values are computed for the curves inside a cell ROI (not the substrate ROI) and follow the ROIs, the thickness and $\nu$ without computing again.

## 14. Height maps

**Flatten**, along the scan lines (x), on the pixels of the region of the map: order 0 removes the median of each line, orders 1 and 2 remove the polynomial fitted on each line (offset and slope, and curvature).

**Z motor steps** (JPK Smart Mapping, maps higher than the range of the piezo). The height is the piezo plus the z motor, and each move of the motor leaves an offset in the height (also in the middle of a line). The map is cut into parts at each move of the motor, in the order of the curves (the offset after a move depends on the previous positions of the motor, not only on its position). The offsets $o$ of the parts are fitted by least squares on the pairs of neighbouring pixels $p$, $q$ of two parts:

$$(h_q - o_q) - (h_p - o_p) = s_{pq}$$

$s_{pq}$ is the slope of the surface (mean of the height differences on each side of the pair, in each part). A pair weighs the number of sides with a slope (1 or 2), and 0.05 without slope (across the lines, the neighbouring lines are often in other parts: the slope is taken as 0). The pairs with a residual above $3 \times 1.4826$ MAD are removed and the fit done again; the largest part is the reference. The levelling is done before the flatten.

**Planefit**: the plane fitted on a substrate ROI is subtracted from the height maps.

**ROI assistance**: the pixels of a map sorted into the ROIs from a few pixels marked in each ROI (as ilastik). Each pixel is described by the computed maps (height, elasticity...), centered on their median and divided by their MAD (log of the moduli), smoothed at 1, 2 and 4 pixels, with their gradient and local spread. A random forest [36] (50 trees) gives each pixel a probability for each ROI; the pixels below the confidence threshold, or in groups smaller than the minimum size, are left in no ROI. *Dome* mode (cells that look alike, plant tissue): the map is cut on the convexity of the height, minus its Laplacian smoothed over 2 µm (at least 1.5 pixels): positive on the cells, negative in the grooves, 0 on a flat or tilted substrate, whatever the tilt of the sample or the curvature of the organ (on the side of a hypocotyl the cells have no top in the height). A watershed from the maxima of the convexity (grey reconstruction, one region per dome, boundaries in the grooves) gives the domes, and each ROI takes the whole domes its marks touch; the flat substrate is not taken with a cell. The steps of the z motor (JPK Smart Mapping) should be levelled first (Flatten), else they make straight grooves along the lines.

## 15. Statistics

- **SuperPlots**: one value per file, the median of its curves (the mean for the events per curve), and statistics on the replicates.
- **Tests on the means of the replicates**: t-test, paired or not, Tukey HSD for all the pairs, Holm correction, Fieller interval for the fold change.
- **Mixed-effects model on the curves**: value = mean of the condition + offset of the replicate + offset of the file + residual, by REML (statsmodels).
- **Violin plots** (Plots and Groups tabs): the outline of each violin is a kernel density estimate of the values, with a Gaussian kernel of bandwidth $h = a\, \min(\sigma, \mathrm{IQR}/1.349)\, n^{-1/5}$ (Scott's rule [37] as computed by SciPy, with the robust spread of Silverman [38]; $\sigma$: standard deviation of the values, IQR: interquartile range, $n$: number of values, $a$: bandwidth factor of the violin options, 1 by default). For normal values $\mathrm{IQR}/1.349 = \sigma$; a few aberrant values (failed fits) do not widen the bandwidth. The density is drawn from $2h$ below the smallest value to $2h$ above the largest one, or between the smallest and largest values with *Cut*, on 100 points (seaborn). With the log scale, it is computed on $\log_{10}$ of the values (values $\le 0$ left out). Width: *Same width*, all the violins with the same maximum width; *Same area*, the same area; *Number of values*, the area proportional to the number of values. Boxes: median, quartiles, whiskers at the last values within 1.5 IQR of the quartiles; notches: 95 % confidence interval of the median, $\pm 1.57\, \mathrm{IQR}/\sqrt{n}$. Points: *Strip*, random horizontal shift; *Beeswarm*, shift proportional to the density at the value (quasirandom, van der Corput sequence). Automatic Y range on a linear scale, when values are far from the others (beyond 3 IQR of the quartiles): from the 0.5th to the 99.5th percentile of the violins (and at least their whiskers), the number of values outside written above or below their violin; these values are kept in the statistics. The violin of all the curves behind a SuperPlot uses the same density and Y range, with the bandwidth factor and *Cut* of the Plots tab.

## 16. Curve sorting

Good and bad curves learned from a few curves marked by the user (in any file), whatever the experiment: nothing is assumed about the bad curves. Each curve is described by its shape and a few numbers:

- **Shape**: approach and retraction resampled to 32 points each (means of consecutive parts of the curve), relative to the baseline of the approach, divided by the median force range of all the files. The typical shapes of the experiment are the principal components (10) of all the curves; each curve gives its 10 coordinates and its distance to them (reconstruction error).
- **Numbers**: force range, adhesion, noise of the baseline, largest jump of the approach and of the retraction (divided by the median force range), height range (divided by its median), and the $R^2$ of the elasticity fit when computed.

Extremely randomized trees [35] (200 trees, all the features at each split, classes weighted by their number of marks) learn the marks and give each curve a probability to be bad; the curves at 0.5 or more are discarded, the marked curves keep their mark. At least 2 good and 2 bad marks are needed, 5 to 10 of each kind of curve recommended. The raw points of the curves are not used as features: with a few marks, the noise of some of them would separate the marks by chance.

## References

1. Savitzky A, Golay MJE. Smoothing and differentiation of data by simplified least squares procedures. *Anal. Chem.* 36:1627–1639 (1964). [doi:10.1021/ac60214a047](https://doi.org/10.1021/ac60214a047)
2. Hertz H. Ueber die Berührung fester elastischer Körper. *J. Reine Angew. Math.* 92:156–171 (1882). [doi:10.1515/crll.1882.92.156](https://doi.org/10.1515/crll.1882.92.156)
3. Sneddon IN. The relation between load and penetration in the axisymmetric Boussinesq problem for a punch of arbitrary profile. *Int. J. Eng. Sci.* 3:47–57 (1965). [doi:10.1016/0020-7225(65)90019-4](https://doi.org/10.1016/0020-7225(65)90019-4)
4. Barber JR, Billings DA. An approximate solution for the contact area and elastic compliance of a smooth punch of arbitrary shape. *Int. J. Mech. Sci.* 32:991–997 (1990). [doi:10.1016/0020-7403(90)90003-2](https://doi.org/10.1016/0020-7403(90)90003-2)
5. Rico F, Roca-Cusachs P, Gavara N, et al. Probing mechanical properties of living cells by atomic force microscopy with blunted pyramidal cantilever tips. *Phys. Rev. E* 72:021914 (2005). [doi:10.1103/PhysRevE.72.021914](https://doi.org/10.1103/PhysRevE.72.021914)
6. Bilodeau GG. Regular pyramid punch problem. *J. Appl. Mech.* 59:519–523 (1992). [doi:10.1115/1.2893754](https://doi.org/10.1115/1.2893754)
7. Lekka M, Navajas D, Radmacher M, Podestà A (eds). *Mechanics of Cells and Tissues in Diseases, Volume 1: Biomedical Methods*, section 2.2, table 2.2.1. De Gruyter (2023). [doi:10.1515/9783110640632](https://doi.org/10.1515/9783110640632)
8. Briscoe BJ, Sebastian KS, Adams MJ. The effect of indenter geometry on the elastic response to indentation. *J. Phys. D: Appl. Phys.* 27:1156–1162 (1994). [doi:10.1088/0022-3727/27/6/013](https://doi.org/10.1088/0022-3727/27/6/013)
9. Garcia PD, Garcia R. Determination of the elastic moduli of a single cell cultured on a rigid support by force microscopy. *Biophys. J.* 114:2923–2932 (2018). [doi:10.1016/j.bpj.2018.05.012](https://doi.org/10.1016/j.bpj.2018.05.012)
10. Reissner E. Stresses and small displacements of shallow spherical shells. *J. Math. Phys.* 25:80–85 and 279–300 (1946). [doi:10.1002/sapm194625180](https://doi.org/10.1002/sapm194625180), [doi:10.1002/sapm1946251279](https://doi.org/10.1002/sapm1946251279)
11. Calò A, Reguera D, Oncins G, et al. Force measurements on natural membrane nanovesicles reveal a composition-independent, high Young's modulus. *Nanoscale* 6:2275 (2014). [doi:10.1039/C3NR05107B](https://doi.org/10.1039/C3NR05107B)
12. Vorselen D, Piontek MC, Roos WH, et al. Mechanical characterization of liposomes and extracellular vesicles, a protocol. *Front. Mol. Biosci.* 7:139 (2020). [doi:10.3389/fmolb.2020.00139](https://doi.org/10.3389/fmolb.2020.00139)
13. Roduit C, Sekatski S, Dietler G, et al. Stiffness tomography by atomic force microscopy. *Biophys. J.* 97:674–677 (2009). [doi:10.1016/j.bpj.2009.05.010](https://doi.org/10.1016/j.bpj.2009.05.010)
14. Janel S, Popoff M, Barois N, et al. Stiffness tomography of eukaryotic intracellular compartments by atomic force microscopy. *Nanoscale* 11:10320–10328 (2019). [doi:10.1039/C8NR08955H](https://doi.org/10.1039/C8NR08955H)
15. Sokolov I, Iyer S, Subba-Rao V, et al. Detection of surface brush on biological cells in vitro with atomic force microscopy. *Appl. Phys. Lett.* 91:023902 (2007). [doi:10.1063/1.2757104](https://doi.org/10.1063/1.2757104)
16. Iyer S, Gaikwad RM, Subba-Rao V, et al. Atomic force microscopy detects differences in the surface brush of normal and cancerous cells. *Nat. Nanotechnol.* 4:389–393 (2009). [doi:10.1038/nnano.2009.77](https://doi.org/10.1038/nnano.2009.77)
17. Makarova N, Lekka M, Gnanachandran K, et al. Mechanical way to study molecular structure of pericellular layer. *ACS Appl. Mater. Interfaces* 15:35962–35972 (2023). [doi:10.1021/acsami.3c06341](https://doi.org/10.1021/acsami.3c06341)
18. Guz N, Dokukin M, Kalaparthi V, et al. If cell mechanics can be described by elastic modulus: study of different models and probes used in indentation experiments. *Biophys. J.* 107:564–575 (2014). [doi:10.1016/j.bpj.2014.06.033](https://doi.org/10.1016/j.bpj.2014.06.033)
19. Efremov YM, Wang WH, Hardy SD, et al. Measuring nanoscale viscoelastic parameters of cells directly from AFM force-displacement curves. *Sci. Rep.* 7:1541 (2017). [doi:10.1038/s41598-017-01784-3](https://doi.org/10.1038/s41598-017-01784-3)
20. Efremov YM, Okajima T, Raman A. Measuring viscoelasticity of soft biological samples using atomic force microscopy. *Soft Matter* 16:64–81 (2020). [doi:10.1039/C9SM01020C](https://doi.org/10.1039/C9SM01020C)
21. Ting TCT. The contact stresses between a rigid indenter and a viscoelastic half-space. *J. Appl. Mech.* 33:845–854 (1966). [doi:10.1115/1.3625192](https://doi.org/10.1115/1.3625192)
22. Tejedor JR, Garcia R. High-throughput nanorheology of living cells powered by supervised machine learning. *Adv. Intell. Syst.* 7:2400867 (2025). [doi:10.1002/aisy.202400867](https://doi.org/10.1002/aisy.202400867)
23. PyFMRheo (PyFMLab), DyNaMo, INSERM. [github.com/DyNaMo-INSERM/PyFMlab_DyNaMo](https://github.com/DyNaMo-INSERM/PyFMlab_DyNaMo)
24. Alcaraz J, Buscemi L, Grabulosa M, et al. Microrheology of human lung epithelial cells measured by atomic force microscopy. *Biophys. J.* 84:2071–2079 (2003). [doi:10.1016/S0006-3495(03)75014-0](https://doi.org/10.1016/S0006-3495(03)75014-0)
25. Alcaraz J, Buscemi L, Puig-de-Morales M, et al. Correction of microrheological measurements of soft samples with atomic force microscopy for the hydrodynamic drag on the cantilever. *Langmuir* 18:716–721 (2002). [doi:10.1021/la0110850](https://doi.org/10.1021/la0110850)
26. Mesbah I, Sumbul F, Valotteau C, Rico F. Single-molecule force spectroscopy: experiments, analysis, and simulations. In Santos NC, Carvalho FA (eds), *Atomic Force Microscopy: Methods and Protocols*, 2nd ed., *Methods Mol. Biol.* vol. 3077, chap. 5, pp. 105–136 (2026). [doi:10.1007/978-1-0716-5555-9_5](https://doi.org/10.1007/978-1-0716-5555-9_5)
27. Evans E, Ritchie K. Dynamic strength of molecular adhesion bonds. *Biophys. J.* 72:1541–1555 (1997). [doi:10.1016/S0006-3495(97)78802-7](https://doi.org/10.1016/S0006-3495(97)78802-7)
28. Dudko OK, Hummer G, Szabo A. Intrinsic rates and activation free energies from single-molecule pulling experiments. *Phys. Rev. Lett.* 96:108101 (2006). [doi:10.1103/PhysRevLett.96.108101](https://doi.org/10.1103/PhysRevLett.96.108101)
29. Friddle RW, Noy A, De Yoreo JJ. Interpreting the widespread nonlinear force spectra of intermolecular bonds. *Proc. Natl. Acad. Sci. USA* 109:13573–13578 (2012). [doi:10.1073/pnas.1202946109](https://doi.org/10.1073/pnas.1202946109)
30. Gumí-Audenis B, Giannotti MI. Structural and mechanical characterization of supported model membranes by AFM. In *Biomimetic Lipid Membranes: Fundamentals, Applications, and Commercialization*, pp. 1–27. Springer (2019). [doi:10.1007/978-3-030-11596-8_1](https://doi.org/10.1007/978-3-030-11596-8_1)
31. Garcia PD, Guerrero CR, Garcia R. Nanorheology of living cells measured by AFM-based force-distance curves. *Nanoscale* 12:9133–9143 (2020). [doi:10.1039/C9NR10316C](https://doi.org/10.1039/C9NR10316C)
32. Ding EA, Kumar S. Frequency-dependent cellular microrheology with pyramidal atomic force microscopy probes. *Biophys. J.* 125:3087–3094 (2026). [doi:10.1016/j.bpj.2025.10.037](https://doi.org/10.1016/j.bpj.2025.10.037)
33. Yamasaki Y, Okano K, Mimura T, Tsugawa S, Hosokawa Y. Simultaneous quantification of cell wall elasticity and turgor pressure in live plant cells by elastic shell theory analysis and AFM. *Planta* 261:131 (2025). [doi:10.1007/s00425-025-04683-4](https://doi.org/10.1007/s00425-025-04683-4)
34. Beauzamy L, Derr J, Boudaoud A. Quantifying hydrostatic pressure in plant cells by using indentation with an atomic force microscope. *Biophys. J.* 108:2448–2456 (2015). [doi:10.1016/j.bpj.2015.03.035](https://doi.org/10.1016/j.bpj.2015.03.035)
35. Geurts P, Ernst D, Wehenkel L. Extremely randomized trees. *Machine Learning* 63:3–42 (2006). [doi:10.1007/s10994-006-6226-1](https://doi.org/10.1007/s10994-006-6226-1)
36. Breiman L. Random forests. *Machine Learning* 45:5–32 (2001). [doi:10.1023/A:1010933404324](https://doi.org/10.1023/A:1010933404324)
37. Scott DW. *Multivariate Density Estimation: Theory, Practice, and Visualization*. Wiley (1992). [doi:10.1002/9780470316849](https://doi.org/10.1002/9780470316849)
38. Silverman BW. *Density Estimation for Statistics and Data Analysis*. Chapman and Hall (1986). [doi:10.1201/9781315140919](https://doi.org/10.1201/9781315140919)
39. Hochmuth RM, Shao JY, Dai J, Sheetz MP. Deformation and flow of membrane into tethers extracted from neuronal growth cones. *Biophys. J.* 70:358–369 (1996). [doi:10.1016/S0006-3495(96)79577-2](https://doi.org/10.1016/S0006-3495(96)79577-2)
40. Brochard-Wyart F, Borghi N, Cuvelier D, Nassoy P. Hydrodynamic narrowing of tubes extruded from cells. *Proc. Natl. Acad. Sci. USA* 103:7660–7663 (2006). [doi:10.1073/pnas.0602012103](https://doi.org/10.1073/pnas.0602012103)
41. Derényi I, Jülicher F, Prost J. Formation and interaction of membrane tubes. *Phys. Rev. Lett.* 88:238101 (2002). [doi:10.1103/PhysRevLett.88.238101](https://doi.org/10.1103/PhysRevLett.88.238101)
42. Mahaffy RE, Shih CK, MacKintosh FC, Käs J. Scanning probe-based frequency-dependent microrheology of polymer gels and biological cells. *Phys. Rev. Lett.* 85:880–883 (2000). [doi:10.1103/PhysRevLett.85.880](https://doi.org/10.1103/PhysRevLett.85.880)
