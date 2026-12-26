# How the P1D was made, and which mean flux to use

## In short

The recipe is the simple one: extract the skewers, take the target mean fluxes from DESI DR1, multiply τ of each line by the factor that gives that mean flux, compute the P1D. **The files called
`dr1` are exactly that, and nothing else.**

There is one obstacle. DESI DR1 measures the mean flux of Lyα only; it gives no mean flux for Si III or Si II. One can be *derived* from the metal contamination that DR1 fits, but only by
assuming how the metals relate to Lyα, and in TNG50-2 that assumption fails: at the derived mean fluxes, the simulated Lyα–metal correlation is three to four times the one DR1 fits. So there are
two more versions, which differ **only in the factor that multiplies τ of the metals**:

| version | Lyα | metals | what it answers |
|---|---|---|---|
| **`dr1`** | DR1 mean flux | rescaled to the mean flux *derived* from DR1 | the simple recipe |
| **`dr1_cross`** | the same | rescaled so that their correlation with Lyα is the one DR1 fits | contamination of the size seen in the data |
| **`lya_only`** | the same | τ as it comes out of the simulation | what TNG50-2 predicts |

![The total against DESI DR1](figures/P1D_totals.png)

*Left: the total P1D on the scales of DR1. With `dr1` (grey) the metals make it oscillate far more than the data (squares); with `dr1_cross` (purple) it follows them. Right: what the metals add to the Lyα
auto. The dashed lines are k = 4 and 8 cMpc⁻¹.*

**Recommendation:** `dr1_cross` for contamination of a realistic size; `dr1` to see every term clearly, or to stress-test a model.

## Step by step

### 1. The skewers

IllustrisTNG TNG50-2, snapshot 25, z = 3.008, L = 51.668 cMpc. A regular lattice of 1024² skewers through the whole box along each of x, y and z (3,145,728 in all), 0.0505 cMpc apart, with
2 km/s pixels. For every skewer, τ of Lyα, Si III 1206.50 Å, Si II 1193.29 Å and Si II 1190.42 Å, each stored separately and **as computed, with no rescaling**. The abundance of each ion follows from the
gas of the simulation and its metals (Cloudy tables of SkewerJAX-core).

### 2. The target mean fluxes

**Lyα: measured.** The baseline fit of DESI DR1 (Chaves-Montero et al., arXiv:2601.21432) gives F̄ = 0.6851 at z = 3.0 and 0.6347 at z = 3.2; interpolated to z = 3.008, **F̄ = 0.6831**.

**Metals: derived.** DR1 models the contamination as shifted, scaled copies of Lyα, δ_F(v) = δ(v) + Σ A_x δ(v + Δv_x), with A_x = f_x/(1 − F̄), and fits f_x. If the metal really is an optically thin copy, τ_x = A_x τ_Lyα, its
mean flux is F̄_x = F̄^A_x. With the fitted values at z = 2.2 and 4.2 and a power law in 1 + z between them:

| line | from DR1 (z = 2.2 → 4.2) | at z = 3.008 | A_x | F̄_x |
|---|---|---|---|---|
| Si III 1206 | f = 0.0152 → 0.0183 | f = 0.01657 | 0.0523 | **0.9803** |
| Si II 1193 | f = 0.0252 → 0.0076 | f = 0.01445 | 0.0456 | **0.9828** |
| Si II 1190 | r = 2.29 → 1.82 times the thin doublet ratio, 0.481 | r = 2.06, so A_1190 = 0.989 A_1193 | 0.0451 | **0.9830** |

The Si III value is the one SkewerJAX-stats uses; the Si II ones repeat the same derivation (`skewerjax_hires/config.py`).

### 3. The rescaling

Each line gets **one number**, A, the same for all skewers and all three axes: τ → A τ, with A solved so that the mean of e^(−Aτ) over every pixel is the target.

| | ⟨F⟩ as simulated | `dr1`: ⟨F⟩ | A | `dr1_cross`: ⟨F⟩ | A | `lya_only`: ⟨F⟩ | A |
|---|---|---|---|---|---|---|---|
| Lyα | 0.5388 | 0.6831 | 0.4048 | 0.6831 | 0.4048 | 0.6831 | 0.4048 |
| Si III 1206 | 0.9976 | 0.9803 | 1285 | 0.9959 | 4.94 | 0.9976 | 1 |
| Si II 1193 | 0.9994 | 0.9828 | 10,229 | 0.9962 | 135.9 | 0.9994 | 1 |
| Si II 1190 | 0.9995 | 0.9830 | 19,823 | 0.9970 | 135.9 | 0.9995 | 1 |
| total | | 0.6551 | | 0.6764 | | 0.6808 | |

### 4. The P1D

δ = F/⟨F⟩ − 1 for each line and for the total, F_total = the product of the four transmissions; P1D is the mean over the skewers of |FFT(δ)|² δv/N_pix, and the crosses likewise, on the native modes of the box.
Definitions in [conventions.md](conventions.md).

## Why not stop at `dr1`

The factors are the warning sign: to reach the derived mean fluxes, τ of Si III has to grow 1285 times and τ of Si II ten to twenty thousand times. The reason is that in the simulation the metals are **not** a faint copy of
Lyα. They sit in a few dense, narrow absorbers which are already saturated: before any rescaling, 60 to 70 % of
their absorption comes from pixels with τ > 1. Once a line is black, a larger τ hardly lowers the mean flux, so the factor runs away.

![The same gas in every line](figures/same_gas.png)

*The same gas in the four lines, with the factors of `dr1`. The metals absorb in the cores of the strongest Lyα absorbers, and are fully saturated.*

This has two consequences.

**1. The correlation with Lyα comes out too strong.** The same mean flux gives much more correlation if the absorption is concentrated where Lyα absorbs. DR1 does not measure the metals' mean flux; it measures precisely that
correlation, so it can be compared directly. The amplitude of the Lyα–metal cross over the Lyα auto, with the oscillation taken out, averaged over 0.0015 < k < 0.02 s/km:

| | DR1's best fit | `dr1` | `dr1_cross` | `lya_only` |
|---|---|---|---|---|
| Lyα × Si III | 0.024 | **0.094** | 0.023 | 0.013 |
| Lyα × Si II 1193 | 0.019 | **0.063** | 0.019 | 0.003 |

`dr1_cross` is defined by this row: the factor of each metal is the one that gives DR1's amplitude (solved on 3 × 64² skewers, hence 0.023 and not 0.024; 1190 takes the factor of 1193, as the two lines of one ion must).
Only the amplitude is matched; the shape in k is the simulation's. The wide grey curve is DR1's fit:

![The choices compared](figures/P1D_treatments.png)

**2. Some skewers become unphysical.** A few absorbers get such a large τ that their damping wings darken the whole box (0.7 % of the skewers). They look bad but matter little: without them (`dr1_nowings`)
the total over the Lyα auto changes by 2 % (4 to 8 cMpc⁻¹).

![A blacked-out skewer](figures/skewer_blacked_out.png)

## Everything else that is not in the simple recipe

| what | why | does it change `dr1`? |
|---|---|---|
| Autos and crosses are written as **terms of the total**: divided by (1 + C)², 1 + C = ⟨F_total⟩ / ∏⟨F_j⟩ | they then add up exactly to the second-order total (`order2`) | by a constant: (1 + C)² = 1.026 in `dr1`, 1.002 in `dr1_cross`. **Multiply by it to get the P1D of a line on its own** (its value is in the header of each table) |
| `dr1_ion`: 1190 takes the factor of 1193 | they are one ion: their τ ratio is fixed by atomic physics, and `dr1` changes it | no: a separate file (total 1 % lower) |
| `dr1_nodla`: without skewers of N_HI > 10^20.3 cm⁻², factors solved again | surveys mask DLAs | no: a separate file (total 1 % higher) |
| `dr1_nowings`: without the blacked-out skewers | the artefact above | no: a separate file (total 2 % lower) |
| `total_apart`, an extra column of `dr1` | the box is shorter than some offsets between lines, so Si III and Si II 1190 end up on top of each other ([conventions.md](conventions.md)) | no: `total` is untouched; they differ by 2.4 % (rms) between 4 and 8 cMpc⁻¹ |
| `G_…` columns | the crosses without the oscillation: smooth, so they can be interpolated | no |
| errors | a jackknife over 48 patches | no |

## What it shows

![The total and the autos](figures/P1D_autos.png)

*`dr1`: the total, the autos, and how much fainter each metal is than Lyα.*

![The crosses](figures/P1D_crosses.png)

*`dr1`: the crosses as they enter the total. Each dot is a mode of the box.*

- Between 4 and 8 cMpc⁻¹ the Lyα–metal crosses almost vanish. What is left is the metals themselves: their autos, Si III × Si II and the oscillation of the Si II doublet.
- The metals' power falls with k more slowly than Lyα's, so their share grows: the total is 1.28 times the Lyα auto on average over 4 to 8 cMpc⁻¹ in `dr1` (1.49 at 8), 1.08 in `dr1_cross` (1.16 at 8), 1.03 in `lya_only` (1.05 at 8).
- The correlation of Lyα with the metals changes sign between 2 and 4 cMpc⁻¹, depending on the line and the version.

![The same gas](figures/P1D_unshifted.png)

*`dr1`: the crosses with the oscillation taken out, over the Lyα auto (above; DR1's fit short-dashed), and the correlation coefficient of each pair (below).*

## Limits

- One simulation, one box, one redshift. The errors do not include what a 51.7 cMpc box lacks.
- The amount of Si III and Si II in the gas depends on the resolution: the Si III factor needed for the same mean flux is about 62,500 in TNG50-4, 5,300 in TNG50-3 and 1,300 in TNG50-2, still falling. The amplitude of the metals is therefore
  a choice (the versions above); the shape of their spectra is the prediction, and its convergence with resolution has not been tested here.
- DR1's fit is used at k < 0.02 s/km. Nothing in the data used here constrains the metals at 4 to 8 cMpc⁻¹.
