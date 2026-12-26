# The P1D of Lyα, Si III and Si II in TNG50-2 at z = 3.008

For fitting a model of the metal contamination up to k ≈ 8 cMpc⁻¹ (0.104 s/km); the tables reach 0.2 s/km (15 cMpc⁻¹).

## Which file

For each version of the metals there are two tables: `*_ions.txt`, with Si II as one (1193 + 1190), and `*_lines.txt`, with the four lines apart. In all of them Lyα has the mean flux of DESI DR1, 0.6831.

| version | the metals | ⟨F⟩ of Si III, 1193, 1190 | use it for |
|---|---|---|---|
| **`dr1`** | at the mean flux derived from DR1 | 0.9803, 0.9828, 0.9830 | the simple recipe; every term large and clear, but the crosses with Lyα are 3 to 4 times what DR1 fits |
| **`dr1_cross`** | at the correlation with Lyα that DR1 fits | 0.9959, 0.9962, 0.9970 | contamination of a realistic size |
| **`lya_only`** | as simulated | 0.9976, 0.9994, 0.9995 | the prediction of TNG50-2 |
| `dr1_ion` | `dr1`, one factor for the Si II doublet | 0.9803, 0.9828, 0.9865 | checks of `dr1` |
| `dr1_nodla` | `dr1` without DLAs | 0.9803, 0.9828, 0.9830 | " |
| `dr1_nowings` | `dr1` without skewers blacked out by damping wings | 0.9818, 0.9865, 0.9867 | " |

How and why: [`docs/method.md`](../docs/method.md). `p1d_TNG50-2_z3.01.npz` has all of them, and each axis of the box apart (`d["dr1/total"]`, `d["dr1/axis1/total"]`; `d.files` lists the names).

## Columns

P1D in km/s, of δ = F/⟨F⟩ − 1. The header of each table repeats the mean fluxes, the factors of τ, the velocity offsets and the conventions.

| column | what |
|---|---|
| `k_s/km`, `k_1/cMpc` | the modes of the box; the second is the first times 76.673 km/s per cMpc |
| `total` | the P1D of the product of the four transmissions: what a spectrum shows |
| `order2` | the sum of all autos and crosses. `total − order2` is made of products of lines |
| `Lya`, `SiIII`, `SiII` | the autos. `SiII` includes the cross of 1193 with 1190 |
| `LyaxSiIII`, `LyaxSiII`, `SiIIIxSiII` | the crosses as they add to the total, **with the factor 2** |
| `G_axb` (`*_lines.txt`) | the cross with both lines on the same gas: smooth in k, **without the factor 2**. The cross in the total is `2 G cos[k (Δv_a − Δv_b)]` |
| `err_…` | the jackknife error, over patches of the box |
| `total_apart` (`dr1` only) | `total` without an artefact of the box (below) |

## Before fitting

1. **Evaluate the model at exactly the tabulated k, with the true Δv. Do not interpolate or rebin the crosses.** The box is 3961.5 km/s long and the offsets of Si II from Lyα are 5571 and 6294 km/s: the modes sample that
   oscillation less than once per period. The values at the tabulated k are exact; between them the curve is unknown. `G` can be interpolated.
2. **The autos and crosses are terms of the total.** They add up to `order2`. To get the P1D of a line on its own, multiply by (1 + C)², with 1 + C from the header (1.026 in `dr1`, 1.002 in `dr1_cross`).
3. **The box puts Si III and Si II 1190 side by side** (63 km/s apart instead of 4024). The autos and crosses are not affected; the products of lines inside `total` are. `total_apart` replaces those products by the ones measured
   with Si II moved away: the difference, 2.4 % (rms) between 4 and 8 cMpc⁻¹, is the size of the effect.
