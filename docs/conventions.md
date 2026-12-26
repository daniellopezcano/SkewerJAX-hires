# Conventions and checks

The definitions behind the numbers. What was done and why: [method.md](method.md).

**Skewers.** 1024² per axis (x, y, z) on a regular lattice, 0.0505 cMpc apart, through the whole box (L = 51.668 cMpc). τ by SkewerJAX-convergence's `default` preset: the crossings of the
Voronoi cells, the Voigt profile integrated over each, the snapshot frame (one scale factor, v = u y + v_pec, u = aH = 76.673 km/s per cMpc), periodic with 3961.5 km/s.

**Pixels.** 2 km/s. On 64² skewers of the y axis, at the mean fluxes of `dr1`, P1D of every line and of the total at 2 km/s agrees with 0.5 km/s to 0.01 % up to k = 0.18 s/km (0.1 % for the metals as
simulated, the narrowest lines).

**P1D.** P_ab(k) = (δv/N_pix) ⟨FFT(δ_a) FFT(δ_b)*⟩ [km/s], δ = T/T̄ − 1, T̄ the mean over every skewer and pixel of the three axes, on the native modes k = 2πm/3961.5 s/km. The figures show k P/π.
Every term is that of the total: 1 + C = T̄/∏T̄_j, δ_j → δ_j/(1 + C) (SkewerJAX-stats, `docs/decomposition.md`), so that the autos and crosses add up to order 2 exactly.

**The mean flux** of each line and the versions of the metals: [method.md](method.md).

**DR1's cross.** Their best fit has 2 A_x D(k) cos(kΔv) P_αα, D(k) = 2 − 2/(1 + e^{−k/k_x}) (`config.dr1_cross`), fitted at k < 0.04 s/km. `dr1_cross` matches its mean over
0.0015 < k < 0.02 s/km only; the shape in k is the simulation's.

**The periodic box.** The offsets from Lyα (2270, 5571, 6294 km/s) are taken modulo the period. At the native modes e^{ikΔv} does not change, so all autos and crosses are exact there. Two things
do change: between the modes the oscillation is not sampled, and lines that are far apart in reality can overlap (Si III and Si II 1190: 63 km/s instead of 4024), which only matters for the orders above 2 of the
total. `measurements.total_apart` corrects them with a copy of the measurement in which Si II is moved by −932 km/s.

**Errors.** Jackknife over 4 × 4 patches of each axis, the A_j fixed.

**Checks.** On the 64² lattice of the y axis: the total agrees with `skewerjax_convergence.run_statistics` to 1.2e-7, order 2 to 2e-6, the factors A_j to the printed digits. The tests compare every estimator with a direct
computation on a synthetic store.
