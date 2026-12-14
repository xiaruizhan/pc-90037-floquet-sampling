# Research and verification record for PC-90037

Recorded in the 15 December 2026 working round. Times below are UTC on 14 December 2026 from the local clock, rounded to minutes. The local date in Asia/Shanghai was already 15 December. This is a summary of observable research and tests. No submission or external review has occurred in this work.

## Sources opened

* [The public problem #727](https://github.com/OpenRSI-Foundation/physics-commons/issues/727) and [the pinned static result](https://github.com/JHollenb/physics-commons-results/blob/034ad7f05e08ae1238e7477ee40d81170c9c3cb1/symbolic/floquet-flat-band/README.md) specify the model, schedule, winding sign, static threshold and net construction.
* [Accepted contribution #924](https://github.com/OpenRSI-Foundation/physics-commons/issues/924) and its [proof at revision ad869391](https://gist.github.com/21iridescent/53e33383f83fb1154bfc1b229f76660e/ad86939189c0ad80b506515a8ff180e336b9e457) supply the spectral-projection bound and the sharp spatial zero-winding theorem used in Section 8.
* [Accepted contribution #925](https://github.com/OpenRSI-Foundation/physics-commons/issues/925) and [proof at revision cf989ba3](https://github.com/21iridescent/pc-90037-floquet-winding/blob/cf989ba3c5f2a566ec3b83d4a8796774f874e8e1/proof.md) supply the forward and backward linear program, prior pulsed examples and the dense-momentum benchmark for large spatial Lipschitz bound.
* The [companion manuscript](../stitch/theorem.md) from this working round provides the interval gluing argument used in Section 8. The first seven sections of [the proof](proof.md) do not depend on it.

## Work and checks

* Around 16:55, read the local research constraints and capsule scope. Retrieved public issues #727, #924 and #925 and the linked proofs. A repository issue search for PC-90037 returned those three items. This search does not establish absolute novelty. The first request for the proposer's pinned file timed out. A separate bounded retry returned the full text by 17:00.
* From 16:56 through 17:03, developed the endpoint obstacle and the quaternion chord comparison. Checked that an argument using only the ordinary endpoint operator-norm distance loses the quadratic spatial correction. An attempted exact radial lift of the moving spherical axis did not establish the full two-dimensional differential norm. The log-based construction used in the proof leaves a fourth-order distance between the noise bounds.
* From 17:04 through 17:07, wrote the finite certificates and explicit rotating construction. Evaluated the two strict comparisons in Section 7 using the earlier proofs, including a feasible point in the full linear program.
* From 17:08 through 17:10, read the companion proof and its control coefficients. A separate in-memory Python test with seed 924925 sampled 50,000 parameter combinations including speed and spatial equalities. Of those, 41,310 selected the time construction. In these cases the segment durations, speeds, spatial costs, sampled endpoint distances, terminal gap and integer phase wraps passed the checks to numerical tolerance. This was an exploratory check of the companion calculation. Its reproducible tests are maintained with that calculation.
* Around 17:09, the first isolated Python invocation failed because the isolated interpreter could not find NumPy. Running with the ordinary interpreter and bytecode generation disabled succeeded. The first version with a scalar phase required extra speed in the rotating region.
* From 17:12 through 17:14, replaced the scalar phase by a common spin rotation and repeated the trajectory, norm and degree checks. This attains the exact speed threshold. Added the endpoint recentering lemma for use with the interval argument.
* From 17:15 through 17:17, derived the spatial equality construction in a diagonal part of the momentum torus. Added and ran a differential check on the modified patch and verified the strict local singular values.

## Reproduction

From the capsule root, with Python and NumPy installed, run

```sh
python3 -B explorations/2026-12-15_joint_sampling/research/check.py
```

The working interpreter reported Python 3.13.0 and NumPy 2.4.6. A run around 17:17 UTC gave a finite error bracket of [0.713766152333, 0.713772298433] after rounding. It tested all sampled matrices on the projected 248 by 248 grid with the six added points and a uniform four-step schedule. The maximum RK4 discrepancy was $3.038\cdot10^{-10}$. The sampled dimensionless speed was $3.9415926536$ and largest numerical differential norm $2.0000000003$ against the analytic bounds $\pi+0.8$ and $2$. Oriented spherical-triangle degrees rounded to zero and minus one. The local patch singular values were $0.6527777778$ and $0.0449643467$.

Around 17:19 UTC, separating radial and angular components in the differential of the spherical logarithm sharpened the theorem. The final script uses this improved derivative bound. It gives radius $0.035867841915632$ and noise bracket $[0.713772290971,0.713772298433]$ after rounding. The comparable static threshold is $0.714474022485$. The numerical integration, degree, speed, and differential checks still passed. The previous bracket used a slightly larger radius and is retained above as a historical test. The gap between the analytic lower and upper bounds is now of sixth order, determining both the quadratic and quartic noise corrections.

The numerical checks illustrate the estimates and catch implementation errors. The universal claims rely on the analytic proof. No general exact threshold at arbitrary fixed positive radius or exact sixth-order coefficient is claimed.

Around 17:22 UTC the same command tested the extra vertex criterion in Section 10. As a control it agreed with the simple zero-error formula at $\gamma=\pi$ on 36 parameter pairs. For $T=1$, $\Omega=L=7$, $\gamma=\pi$, $\Delta=1.5/7$, $\delta=0.6/7$ and $\varepsilon=0.65$ it established identification where (1) alone was inconclusive.
