# Science Lab: how the demos are computed

Developer notes for each demo: the model, the numerical method and why it was chosen,
the accuracy settings, the checks that were run (with results), known limitations, and
pitfalls that were already fixed. Read the relevant section before "simplifying" a demo:
several choices below fix bugs that are easy to reintroduce.

The code comments point here with `METHODS.md § <section>`.

All demos are plain JavaScript in `docs/demos/<slug>/index.html`, with no libraries.
Random numbers come from `Math.random()`. Where a picture needs to look the same every
time (star fields, textures), a small seeded linear congruential generator `rng(seed)` is used.

Common checks used throughout:

- **χ²/dof** compares a histogram with the expected counts: Σ (observed − expected)² / expected
  over bins with expected ≥ 5, divided by (number of such bins − 1). About 1 means the data fit
  the theory as well as randomness allows; single runs of 1.5–2 happen by chance, so judge
  over repeated runs.
- **Fringe visibility** (double slit, quantum eraser): average height of the bins at bright-fringe
  positions vs the bins at dark-fringe positions, (bright − dark) / (bright + dark).

---

## 1. Double-slit experiment (`double-slit`)

### Model
Paraxial Fresnel (Fresnel–Kirchhoff) diffraction from two slits of width *a*, centres ±*d*/2,
light of wavelength λ, screen at distance *L*. The complex field at screen position *y* from
one slit spanning [x₁, x₂] is, up to a constant,

ψ(y) ∝ [C(v₂) − C(v₁)] + i [S(v₂) − S(v₁)],  v = (x − y)·√(2/(λL))

where C and S are the Fresnel integrals.

- Detector off: P(y) ∝ |ψ_left + ψ_right|² (the two waves interfere).
- Detector on: the particle's slit is known, so P(y | slit) ∝ |ψ_slit|². Each slit is equally
  likely, so the overall pattern is ½(|ψ_L|²/∫|ψ_L|²) + ½(|ψ_R|²/∫|ψ_R|²).

This one formula covers the far field (it reduces to the textbook cos²·sinc² pattern) and the
near field (two separate geometric stripes).

### Numerics
- **Fresnel integrals** `fresnelCS(x)`: power series for |x| < 4, asymptotic expansion for |x| ≥ 4.
  - Series: with z = π x²/2, C = x Σ (−1)ⁿ z²ⁿ / ((2n)! (4n+1)), S = x Σ (−1)ⁿ z²ⁿ⁺¹ / ((2n+1)! (4n+3)).
    Terms are built by recurrence (a_k = a_{k−1}·z/k), not with factorials.
  - Asymptotic: f = (1 − 3/(πx²)²)/(πx), g = (1 − 15/(πx²)²)/(π²x³);
    C = ½ + f sin(πx²/2) − g cos(πx²/2), S = ½ − f cos(πx²/2) − g sin(πx²/2).
  - Why switch at 4: the series loses digits to cancellation as z grows (terms reach ~10¹⁰ at x = 4),
    and the asymptotic form is already accurate to ~10⁻⁷ there.
- **Tables:** |ψ_L|², |ψ_R|² and the detector-off intensity are computed on a grid of M points over
  ±R, where M = clamp(⌈2R·8 / fringe⌉, 4000, 40000), so there are about 8 points per fringe.
  - If the grid still can't resolve fringes (step > fringe/6), the detector-off table uses
    |ψ_L|² + |ψ_R|² instead (the fringes would average out in the 90 screen bins anyway) and a
    warning is shown.
- **Sampling a landing spot:** inverse-CDF sampling. A cumulative table (trapezoid rule) is
  built once per setting; each particle draws u ∈ [0, total), binary-searches the table and
  interpolates linearly.
  - Why: rejection sampling wastes most draws when the pattern is narrow or has deep zeros,
    and gets slow in the near-field presets.
- **Screen range:** auto-zoom H = (d + a)/2 + 1.25·λL/a. Sampling range R = max(H, (d+a)/2 + λL/a) + 3·λL/a,
  so particles can land off the screen ("Missed screen" card).
- **Theory per bin:** differences of the same CDF at the bin edges, so the dashed theory line is
  exactly the distribution being sampled.
- **Which slit:** the barrier is drawn in pixels; a particle passes if its random height falls
  inside a drawn slit gap. So "Hit the barrier %" follows the *drawing*, not the real mm sizes.

### Statistics shown
- **Regime** d·a/(λL): < 0.3 far field, < 5 in between, ≥ 5 near field. Two humps separate when
  d > λL/a, which is the same as d·a/(λL) > 1.
- **Fringe visibility**: only reported in the far field (d·a/(λL) < 0.3) and when fringes are at
  least 3 bins wide. Bright bins are within ±0.12 of a fringe phase of 0; dark bins within ±0.12 of 0.5;
  only bins within 0.6·λL/a of the centre count.
- **Pattern fits best**: χ²/dof against the interference model and the no-interference model.
  If the two models differ by less than 3% (total variation), it reports that both agree
  (beams barely overlap) instead of picking one.

### Checks run
- Fresnel integrals vs reference values: C(1), S(1), C(3), S(3), C(5), S(5) within 2×10⁻⁷.
- Far-field preset vs the textbook Fraunhofer formula: max bin difference 5×10⁻⁴ (peak bin 0.061).
- 5,000 particles per preset, detector off and on: χ²/dof 0.9–1.1 in all 6 cases; left/right ≈ 50/50.
- Far-field visibility: 0.90 measured vs 0.90 theory (off); 0.08 vs ≈ 0 (on).
- Near-field preset: models agree (beams barely overlap), as expected.

### Limitations
- Scalar, paraxial diffraction; no polarisation; the slits are perfectly thin and straight.
- The detector is ideal (it always tells which slit, and doesn't disturb anything else).

### Pitfalls already fixed
- An earlier far-field-only version could only show a thick mixed hump with the detector on.
  Do not go back to the far-field formula: the near-field presets depend on Fresnel.
- The screen once showed only ±15 mm while the detector-on pattern was ±25 mm wide, so the hump
  looked like random noise. Keep the auto-zoom.
- Slit separation must stay ≥ width + 0.05 mm (`constrain()`), otherwise the slits overlap.

---

## 2. Gravitational lensing (`gravitational-lensing`)

### Model
Point-mass thin lens in weak gravity. Angles in arbitrary "sky units":

β = θ − θ_E² · θ / |θ|²   (2-D vectors, θ measured from the lens)

The Einstein radius for real scenarios is θ_E² = (4GM/c²)·D_LS / (D_L·D_S), with
4GM/c² = 2 × 2.9532 km per solar mass. Distances are Euclidean: the expansion of the universe
is ignored, which the page says.

### Numerics
- **Ray shooting** `shoot()`: for every pixel of the 360×360 view (±2.5 units), trace back to the
  source plane with the lens equation and copy the colour found there. Surface brightness is
  conserved, so summing the picture gives the magnification.
- **Supersampling:** 2×2 rays per pixel, and **bilinear** lookup in the 512×512 source texture.
  - Why: with one ray per pixel and nearest-pixel lookup the measured magnification was 5–7% low
    (and even ×0.96 far from the lens, which is impossible). With 2×2 and bilinear it is within 0–2%.
- **Magnification** = (sum of the lensed picture) / (sum of the same picture with no lens).
- **Sky units ↔ real angles:** the on-screen θ_E (units) is 0.75 · √(mass multiplier) · √((1−x)/x) normalised
  to the scenario's default lens position x, capped at 2.2 units; arcseconds per unit = real θ_E / on-screen θ_E.
  The ring drawn on screen therefore always matches the real angle in the cards.
- **Side view:** a 1-D slice along the lens–source line. Image positions θ± = (β ± √(β² + 4θ_E²)) / 2.
  Heights are proportional to distance from the observer, so the bent and "apparent" lines are
  geometrically consistent. The picture is stretched sideways (the page says so).
- **Deflection calculator:** α = 4GM/(c²b), Newton's value α/2. Warnings when b < 1.5 R_s
  (photon capture) or α > 0.1 rad (weak-field formula unreliable).

### Checks run
- Magnification vs the point-source formula μ = (u² + 2)/(u√(u² + 4)): u = 0.2–2.5 within 0–2%.
- Image positions along the axis within 0.004 units of θ±; ring radius 0.743 vs θ_E 0.750.
- Animated pass (point star): peak ×2.66 measured vs ×2.65 theory.
- Calculator: Sun 1.75″ (1919 value), Earth 0.574 mas, Jupiter 0.017″; Newton exactly half.
- Scenarios: cluster 32.9″, galaxy 3.00″, microlensing 0.715 mas, Sun 41.0″ (hidden behind the
  Sun's 959″ disc; ring clears the limb at ~550 AU).

### Limitations
- One point mass; no extended lens mass, shear, or multiple lenses.
- The finite size of the "single star" source slightly changes the peak near u = 0.

---

## 3. Quantum eraser (`quantum-eraser`)

### Model
Photon pairs with polarisation tags: left slit → |H⟩, right slit → |V⟩. The joint state is
ψ_L(y)|H⟩ + ψ_R(y)|V⟩ (Fraunhofer amplitudes, d = 0.3 mm, a = 0.1 mm, λ = 633 nm, L = 1 m).

- Screen alone: P(y) ∝ |ψ_L|² + |ψ_R|² = sinc²(πay/λL) (no fringes).
- Partner measured through a polariser at angle φ: P(A | y) = ½ [1 + sin 2φ · cos(2πdy/λL)], B is the rest.
  So A shows fringes and B anti-fringes with visibility |sin 2φ|.

### Numerics
- Screen positions: rejection sampling from the sinc² envelope (cheap here because the envelope
  is wide and smooth).
- Measurement: for each stored hit, draw A or B with P(A | y) **at measurement time**. Sampling
  y first and the partner result later gives exactly the same joint distribution as quantum
  mechanics, in either order; this is what makes the "decide later" flow honest.
- Theory per bin: 10-point averages of the expected density.

### Visibility metric
- Each bin is divided by the smooth single-slit envelope first (`envBins`), then bright and dark
  phase bins are compared as in the double slit.
  - Why: without the division the hump's own curvature reads as visibility ≈ 0.09, so a noisy
    run could falsely report "fringes".
- The "theory" value uses the same binned metric on the expected counts, so the comparison is fair.

### Checks run (20,000 photons per run, two runs each)
- φ = 0° and 90°: all, A and B visibility 0.00–0.03 (theory 0.00).
- φ = 45°: A 0.89 (theory 0.88), B 0.94–0.95 (theory 0.94) as anti-fringes; all 0.00–0.01.
- φ = 22.5°: A 0.63–0.64 (theory 0.63), B 0.68–0.69 (theory 0.66).
- Screen positions are identical before and after measuring.

### Limitations
- Fixed geometry; far-field amplitudes only.

---

## 4. Black hole up close (`black-hole`)

### Model
Schwarzschild (non-spinning) black hole, units G = c = M = 1. Photon orbits obey

d²u/dφ² = 3u² − u,  with u = 1/r,

with first integral (du/dφ)² = 1/b² − u² + 2u³ = f(u). Horizon r = 2, photon sphere r = 3,
critical impact parameter b_c = √27 ≈ 5.196.

### Numerics
- **Ray paths (section 1):** RK4 on the second-order equation, step dφ = 0.003, starting at r = 400
  with du/dφ = √f(u). Stop at the horizon (u ≥ 0.5) or on the way out (u back below the start).
  Negative-b rays are drawn by mirroring positive-b paths (the integration direction only works
  for b > 0).
- **Bending angle:** total angle swept = 2∫₀^{u₀} du/√f(u) where u₀ is the turning point.
  - Turning point `turnU()`: bisection on (0, 1/3); f is monotonic there for b > b_c.
  - The integrand blows up at u₀, so the integral is rewritten with u = u₀(1 − t²), which makes it
    smooth, and evaluated with the midpoint rule (4000 points). `sweepTo()` also handles a finite
    start radius.
  - Deflection δ = swept − π.
- **Sky view (section 2):** the camera at r_obs looks along +x with a 40° field of view.
  - A pixel's impact parameter is b = r_obs·sin θ / √(1 − 2/r_obs).
  - Total swept angle for a ray from the camera to infinity = ∫ from the camera's u + ∫ from 0,
    tabulated for 2,500 values of b spaced logarithmically in (b − b_c), from 10⁻⁷ up.
    - Why log spacing: the bending diverges logarithmically as b → b_c; even spacing misses the
      photon ring entirely.
  - Outgoing direction angle φ_end = π − swept; rotate by the pixel's azimuth; look up the
    equirectangular sky texture. b < b_c → black (shadow).
- **Shadow size:** sin θ_sh = b_c·√(1 − 2/r)/r. Real black holes: diameter = 2√27·GM/c² / D.

### Checks run
- Integral vs RK4 path directions: identical to 0.01° at b = 5.25, 5.5, 6, 8, 12.
- Weak field b = 100: 0.041223 rad vs series 4/b + 15π/(4b²) + (128/3)/b³ = 0.041221.
- b = 5.19 captured, 5.20 escapes. "Loops once" (δ = 360°) at b = 5.20268.
- Rendered shadow 14.52° vs 14.5° predicted at r = 40.
- M87*: 40 µas (EHT ring ~42); Sgr A*: 54 µas (EHT ~52).

### Limitations
- No spin (Kerr), no accretion disc, no redshift or brightness change of the sky.
- The sky view is static; changing distance rebuilds the table (~0.3 s), so the slider updates on release.

---

## 5. Hydrogen atom (`hydrogen-atom`)

### Model
Exact hydrogen wavefunctions in atomic units (a₀ = 1): ψ = R_nl(r)·Y_lm(θ, φ).

- R_nl = N·e^{−ρ/2}·ρ^l·L^{2l+1}_{n−l−1}(ρ), ρ = 2r/n, N = √((2/n)³ (n−l−1)! / (2n (n+l)!)).
- Generalised Laguerre polynomials `lag()` and associated Legendre functions `Plm()` by the
  standard three-term recurrences.
- **Real** spherical harmonics (p_x, p_y, d_xy, …): m > 0 uses √2·N·P_l^m·cos mφ, m < 0 uses sin |m|φ.
  Real forms match the chemistry-textbook shapes; their overall sign convention doesn't matter.
- Energies E_n = −13.6057/n² eV. Wavelengths from the Rydberg formula with R_H = 10,967,758 m⁻¹
  (hydrogen, vacuum wavelengths).

### Numerics
- **Measuring a position:** r from inverse-CDF sampling of r²R² (4,000-point table up to 4n² + 12);
  direction by rejection from |Y|² with uniform cos θ and φ (bound = grid maximum × 1.05).
  This gives exact |ψ|²-distributed points without a 3-D grid.
- **View size:** radius containing 99.5% of the probability, × 0.95.
- **Slice:** ψ on a 180×180 grid, brightness (|ψ|²/max)^0.35 to make nodes visible, colour by sign.

### Checks run
- ∫ r²R² dr = 1.00000 for 1s … 4f; Y normalisation 0.99999–1.00000.
- ⟨r⟩ = (3n² − l(l+1))/2 exactly for all tested orbitals; radial node counts n − l − 1.
- 20,000 samples of 3d_z²: ⟨r⟩ 10.50 vs 10.50. 2p_z: ⟨cos²θ⟩ 0.601 vs 0.600.
- Balmer 656.5, 486.3, 434.2, 410.3 nm; Lyman-α 121.6 nm; Paschen-α 1875.6 nm (vacuum).

### Limitations
- Non-relativistic, no spin or fine structure; nucleus treated as infinitely heavy.

---

## 6. Fourier epicycles (`fourier-epicycles`)

### Model
A closed path z(t), t ∈ [0, 1), as a complex function, written as Σ c_k e^{2πikt}. Each term is
a circle of radius |c_k| turning k times per loop.

### Numerics
- **Resampling:** the path (including joins, see below) is resampled to NP = 512 points evenly
  spaced along its length (`resample()`), so speed along the drawing is uniform.
- **DFT:** direct O(N²) sum, c_k = (1/N) Σ z_j e^{−2πikj/N} for k = −256…255 (`dft()`), then sorted by
  |c_k|, largest first. 512² ≈ 260k terms is fast enough that an FFT isn't needed.
- **Reconstruction with K circles:** `evalAt(K, t)` sums the first K sorted terms.
- **Error:** RMS distance between the K-circle curve and the resampled points, **only over the
  drawn parts**, as a % of the drawn part's bounding-box diagonal.
- **Drawing the circles:** every circle in use is drawn, however small (minimum 0.5 px radius on
  screen), so the picture matches the slider. The k = 0 term doesn't spin: it's a fixed arm that
  places the drawing, drawn dashed with no circle. The "Circles used" card shows how many spin,
  whether the fixed arm is among them, and how many are under 1 px.
  - Earlier, circles under 0.4 px were skipped and the k = 0 arm was drawn as a circle, so the
    visible count differed from the slider (for example 11 instead of 12 for the square).

### Circles needed
`computeNeeds()` finds the fewest circles (biggest first) that meet each target:

| Target | Test |
|---|---|
| Within 1% | RMS error ≤ 1% of the drawing's size |
| Within 0.1% | RMS error ≤ 0.1% |
| Pixel-perfect | largest distance from the drawing ≤ 0.5 canvas px (`maxErrFor()`) |
| Exact | number of circles larger than 10⁻¹² × the biggest; the rest are exactly zero |

- The search (`fewest()`) is a binary search, because the error almost always falls as circles are
  added biggest-first, followed by a step-up check in case of a small dip.
- "Exact" uses a cut-off of 10⁻¹², because rounding noise sits at 10⁻¹³–10⁻¹⁶ of the biggest circle.
  A cut-off of 10⁻⁹ was too high: it dropped real circles of the figure eight (506 instead of 510).
- Results (512 points): heart 11 / 44 / 221 / 512, star 3 / 15 / 107 / 512,
  square 4 / 16 / 74 / **128**, figure eight 8 / 17 / 18 / 510, spiral 16 / 50 / 202 / 512,
  wave 12 / 53 / 320 / 512. Each was checked: the test passes at that number and fails one below;
  at "Exact" the error is ~10⁻¹² %.
- Symmetry creates exact zeros: the square (4-fold symmetric, traced once) only has circles with
  k ≡ 1 (mod 4), so 128 of the 512 are non-zero.

### Open and multi-stroke drawings
- The circles always trace a closed loop. A drawing counts as open if its ends are more than 8%
  of its size apart (`looksOpen()`); several strokes are always open.
- Strokes are concatenated in drawing order; consecutive strokes are joined by straight segments,
  and the last joins back to the first (resampling closes the loop).
- "Go back along the drawing" instead appends the whole forward path reversed.
- `spans` records which parts of t ∈ [0, 1) are real strokes; everything else is a join, drawn at
  12% opacity. A tap (or a stroke under 8 px) becomes a 4 px circle so dots stay visible.

### Saving
- JSON: `circles` as [k, x, y] (3 decimals), `visible` spans, `circlesInUse`.
  Type `science-lab-fourier-drawing`; `kalpaka-fourier-drawing` (before the move) still opens.
- Links (`#d=`): little-endian Int16 array [version 2, n, inUse, nSpans, S, spans…, k, x·S, y·S, …],
  base64url. S = ⌊32767 / largest coordinate⌋ (≤ 4096) per drawing.
  - Why a per-drawing scale: a fixed 1/32 px step gave 0.3–1.1 px errors after summing many
    circles; the adaptive step gives about 0.05 px.

### Checks run
- All 512 circles reproduce every shape to ~10⁻¹³ %.
- Parseval: mean |z|² equals Σ|c_k|² exactly.
- Square uses only k = 1, −3, 5, −7, … (k ≡ 1 mod 4), as theory says.
- Round trips: JSON within 0.01 px (80 circles) and 0.02 px (all); link within 0.05 px (80) and 0.13 px (all).

---

## 7. Galton board (`galton-board`)

### Model
Each ball makes n independent left/right choices with P(right) = p, landing in bin k = number of
rights. Exact distribution: Binomial(n, p), P(k) = C(n, k) p^k (1 − p)^{n−k};
mean np, σ = √(np(1 − p)). The line is the normal curve with the same mean and σ.

### Numerics
- One `Math.random()` per row per ball. C(n, k) by the multiplicative formula (no factorials).
- The animation follows the same left/right sequence that decides the bin, so animated balls
  pass through the right pegs and land in their own bin.

### Checks run
- Σ P(k) = 1; n = 4 gives 1, 4, 6, 4, 1 (×1/16).
- 50,000 balls: means and σ match np and √(np(1−p)) for (12, 0.5), (20, 0.5), (2, 0.5), (12, 0.2), (20, 0.85).
- χ²/dof over 30 runs of 50,000: mean 1.03 (p = 0.5) and 1.06 (p = 0.2).
- 200 animated balls: 0 landing or peg mismatches.

---

## 8. Chaos: the double pendulum (`chaos`)

### Model
Two point masses (1 kg) on massless rods (1 m), g = 9.81 m/s², no friction. State
(θ₁, θ₂, ω₁, ω₂). With Δ = θ₁ − θ₂ and denominator 3 − cos 2Δ:

- θ₁'' = [−3g sin θ₁ − g sin(θ₁ − 2θ₂) − 2 sin Δ (ω₂² + ω₁² cos Δ)] / (3 − cos 2Δ)
- θ₂'' = [2 sin Δ (2ω₁² + 2g cos θ₁ + ω₂² cos Δ)] / (3 − cos 2Δ)

Energy E = ω₁² + ½ω₂² + ω₁ω₂ cos Δ − 2g cos θ₁ − g cos θ₂ (conserved).

### Numerics
- RK4 with fixed step 0.5 ms (`rk4()`), 40 s of simulated time per run.
- Pendulum i starts at both angles = θ₀ + i·ε.
- **Gap** between pendulums 1 and 2: √(Δθ₁² + Δθ₂² + (0.3 Δω₁)² + (0.3 Δω₂)²), with angle differences
  wrapped to (−π, π]. Sampled every 20 ms.
- **Doubling time:** least-squares fit of ln(gap) vs time over the exponential stretch only
  (gap between 20× its start and 0.05); λ = slope, doubling time = ln 2 / λ.
- **Prediction fails** when the gap first exceeds 0.5.

### Checks run
- Energy drift ~10⁻⁸ % over 40 s (chaotic runs); ~10⁻¹³ % (gentle).
- 120°: λ ≈ 1.5 /s (doubling ≈ 0.45 s); fails at 13.9 s (ε = 10⁻⁶°) vs 17.4 s (ε = 10⁻⁹°).
- 20°: gap barely changes in 40 s (no chaos).
- 5° swing: θ₁ crossings ≈ 2.6 s apart, matching the slow normal mode 2π/√(g(2 − √2)) = 2.62 s.

### Limitations
- Point masses, no friction or air resistance; a real pendulum would slowly lose energy.

---

## 9. Common ancestry and the tree of life (`tree-of-life`)

### Model
- **True tree:** a random ultrametric (clock-like) tree. Start with n present-day species (height 0) and
  join random pairs at increasing heights; n − 1 join heights are uniform random numbers, sorted and
  scaled so the oldest join is 20 Myr (minimum 0.5 Myr). The topology is random-joining (Kingman-like).
- **DNA evolution:** Jukes–Cantor (JC69) as a random process. Along a branch of length t (Myr), each
  letter is hit at random moments (a Poisson process with rate μ per Myr, drawn as exponential waiting
  times); each hit changes it to one of the other three letters at random. This gives exactly the JC
  chance P = ¾·(1 − e^(−4μt/3)) that a letter ends up different, with multiple hits and back-mutations.
  - The hit times for the first 24 letters are stored on each branch (`c.ev`), so the "Watch evolution
    happen" animation replays the very mutations that produced the DNA used in "Be the scientist".
  - An earlier version drew each letter's end state directly from P; the statistics are identical, but
    the timing of mutations wasn't available for the animation.

### Story animation
- Time runs from 21 Myr ago (1 Myr before the first split) to today, over about 15 s.
- At time τ, a branch from a split at height h_p to a node at h_c is drawn up to max(h_c, τ). The
  populations alive at τ are the branches with h_c < τ ≤ h_p, plus leaves.
- Each living population's DNA strip = the parent's DNA at the split, plus the branch's mutations with
  time ≥ τ (`stripAt()`). Letters differing from the root's are highlighted; mutation times appear as ticks.
- Check: at τ = 0 every leaf's strip equals the first 24 letters of its real sequence.

### Numerics
- **Distances:** p = share of differing letters; JC-corrected d = −¾·ln(1 − 4p/3), the estimated number
  of changes per letter. At p ≥ 0.75 (fully scrambled) d is capped at 5 (`JC_MAX`).
- **Tree building:** UPGMA (`upgma()`): repeatedly join the closest pair of clusters, height = distance / 2
  (never below a child's height), and update distances by size-weighted averages.
  - UPGMA assumes a molecular clock, which the simulation obeys; with real data it can fail when
    lineages evolve at different speeds (neighbour-joining or likelihood methods are used then).
- **Dates:** a join's height (changes per letter, per lineage) / μ = Myr ago. The page knows the true μ,
  as if the clock had been calibrated.
- **Scoring:** each internal node is a clade (set of leaves); a rebuilt clade matches if the true tree has
  the same set. Dating error = mean |estimated − true| / true over matched clades.
- **Drawing:** rebuilt-tree branches are rotated (which never changes a tree) so that, where the shapes
  agree, species appear in the true tree's order.

### Real data
Chen & Li (2001), Am. J. Hum. Genet. 68:444–456, doi:10.1086/318206: 53 autosomal intergenic
non-repetitive segments (24,234 bp) in human, chimpanzee, gorilla and orangutan.

| | Human | Chimp | Gorilla | Orangutan |
|---|---|---|---|---|
| Human | – | 1.24 ± 0.07 % | 1.62 ± 0.08 % | 3.08 ± 0.11 % |
| Chimp | | – | 1.63 ± 0.08 % | 3.12 ± 0.11 % |
| Gorilla | | | – | 3.09 ± 0.11 % |

UPGMA on JC-corrected values gives ((human, chimp), gorilla), orangutan. Calibrating the orangutan split
at 12–16 Myr (the paper's range) gives human–chimp 4.7–6.3 Myr and gorilla 6.2–8.3 Myr; the paper
reports 4.6–6.2 and 6.2–8.4. The page shows both. The paper also found that 42% of the 53 segments,
taken one at a time, give a tree that disagrees with the species tree (incomplete lineage sorting); the
page explains this in words but doesn't simulate it.

Context figures, quoted with a source on the page: humans and macaques share about 93% of their DNA and
split about 25 Myr ago (Wikipedia, Rhesus macaque).

### Checks run
- JC: measured p vs ¾·(1 − e^(−8μt/3)) for two species t apart: 7.54% vs 7.59%, 30.90% vs 31.00%,
  65.03% vs 64.85% (10,000 letters, 20 runs); JC estimates 0.0795 / 0.3983 / 1.514 vs true 0.08 / 0.40 / 1.50.
- 300 random 6-species trees at μ = 0.48%/Myr: whole tree correct in 29% (100 letters), 73% (1,000),
  91% (10,000) of runs; mean signed dating error within ±1%. Misses are near-simultaneous splits.
  (A 60-tree run earlier gave 37 / 73 / 92%: the spread is sampling noise.)
- μ = 3.4%/Myr, 10,000 letters: dates biased −35% to −39% without the JC correction, +0.1–0.2% with it.
- Event-based evolution re-checked: 7.53% vs 7.59%, 30.82% vs 31.00%, 64.94% vs 64.85%.
- Correctly rebuilt trees are drawn in the same leaf order as the true tree (15 of 15 checked).
- Animation: populations shown at 21 / 20 / 5 / 0 Myr were 1 / 2 / 4 / 6 for a 6-species tree, as expected.

### Limitations
- One shared mutation rate; no rate variation between sites or lineages; no insertions or deletions.
- No ancestral population variation, so gene trees always match the species tree in the simulation.
- UPGMA only; dates for real apes are DNA divergence dates, which are somewhat older than the population
  splits because ancestral populations were already varied.

---

## 10. Natural selection and drift (`natural-selection`)

### Model
- **Wright–Fisher with selection:** N diploid individuals = 2N gene copies; generations don't overlap.
  With m carriers, each copy of the next generation carries the mutation with chance
  p' = m(1+s) / (m(1+s) + 2N − m) (`pNext()`), so the next count is Binomial(2N, p').
  s is the carriers' relative advantage per copy (s < 0 is harmful, s = 0 neutral). Genotypes are
  not modelled beyond this (no dominance); individuals in the grid are just copies 2i and 2i+1.
- **Part 1 (follow one mutation):** each of the 2N copies is drawn one by one with chance p', so the grid
  shows real individuals. Starts with exactly one mutant copy at a random place.
- **Part 2 (many runs):** the count is drawn directly with `binom()`. Runs stop at loss (0), fixation (2N),
  or a cap of 40·2N generations (never reached in tests). The first 200 paths are kept for drawing.
  N slider is logarithmic: `nOf(v)` = 10 × 10^(2.7·v/100), rounded to 5 (10 to about 5,000).
- **Part 3 (the clock):** neutral, infinite-sites. Each generation, Poisson(2N·μ) new mutations arrive, each as
  a single copy; every active mutation then drifts independently (Binomial(2N, m/2N)). Counts fixations
  over G = 200,000 generations for N = 20 and N = 200 with μ = 0.0005. Theory (Kimura 1968): substitution
  rate = 2Nμ × 1/(2N) = μ, independent of N.

### Theory shown on the page
- Fixation chance of one new copy (Kimura 1962, diffusion approximation): u = (1 − e^(−2s)) / (1 − e^(−4Ns)),
  and 1/(2N) when s = 0 (`kimura()`).
- Neutral, given fixation: mean time ≈ 4N generations. Given loss: mean time ≈ 2·ln(2N) (Kimura & Ohta 1969).
- "Who's in charge?" label from 4Ns: |4Ns| < 1 luck, > 10 selection, in between both.

### Numerics
- `binom(n, p)`: uses symmetry for p > 0.5. When n·p < 30 it is exact, by skipping ahead with geometric gaps
  (cost ~ n·p, which matters because most runs sit at a few copies). Otherwise a rounded normal
  N(np, np(1−p)), clamped to [0, n]; with mean ≥ 30 the error is far below the Monte Carlo noise.
- `poisson()`: Knuth's product method (means are small: 2Nμ ≤ 0.2).
- The diffusion formula is an approximation. For checks with small N or large |s|, the exact Wright–Fisher
  fixation chance was computed by solving the Markov chain (Gauss–Seidel on the 2N+1 states):
  N = 50, s = 0.05 → 9.355% (Kimura 9.517%); N = 10, s = −0.02 → 3.317% (Kimura 3.330%);
  N = 50, s = −0.01 → 0.314%; N = 200, s = 0.02 → 3.894%.

### Checks run
- `binom` mean and variance correct for (n, p) = (100, 0.01), (200, 0.3), (10000, 0.0002), (10000, 0.4).
- Neutral N = 50: fixed 1.015% (and 0.997% over 400,000 runs) vs 1%; time to fix 193 vs 4N = 200;
  time to loss 8.5 vs 2·ln(2N) = 9.2 (the formula is an asymptotic approximation).
- Neutral N = 200: 0.260% vs 0.25%; time to fix 759 vs 800; time to loss 11.2 vs 12.0.
- N = 50, s = +0.01: 2.30% vs 2.29%. N = 50, s = −0.01: 0.335% vs exact 0.314% (z = 0.7).
  N = 200, s = 0.02: 3.896% vs exact 3.894%.
- Two cases first looked ~2.6 SE low against Kimura; against the exact chain values, 100k–400k runs gave
  z between −0.3 and +0.1, so it was the approximation plus chance, not a bug.
- Clock, three runs each: 96 / 98 / 96 fixations at N = 20 (about 4,000 mutations born) and 101 / 91 / 95
  at N = 200 (about 40,000 born); rates 0.00048–0.000505 vs μ = 0.0005.

### Limitations
- One locus, no recombination, no dominance, constant N, random mating, no migration.
- Part 3 is strictly neutral; the real molecular clock also has nearly-neutral mutations and rate variation.

---

## 11. Everyone's common ancestor (`common-ancestor`)

### Model
- **Mother-lines (sections 1–3):** haploid Wright–Fisher, N women per generation, each woman's mother drawn
  uniformly from the previous generation. Looking backwards, k lines become the number of distinct mothers
  among k uniform picks. The time T until one line is left is the age of the common mother-line ancestor.
- **Both parents (section 4):** N people per generation; each picks two different parents uniformly
  (no sexes, so it is Chang's 1999 model). Each person in the past holds a bit set of today's people
  descended from them; going back, each child's set is OR-ed into both parents. Records per generation the
  share who are ancestors of all (full set) and of none (empty set). MRCA = first generation with a full set;
  "all or none" (identical ancestors point, IAP) = first generation where every set is full or empty.

### Theory
- Kingman coalescent with N copies: with k lines, a merge happens at rate C(k,2)/N, so the mean wait is
  2N/(k(k−1)); E[T] = Σ_{k=2}^{n} 2N/(k(k−1)) = 2N(1 − 1/n), and Var[T] = Σ (2N/(k(k−1)))².
  Pair mean = N. For the whole population (n = N): mean ≈ 2N, SD ≈ 1.077N, last-two wait ≈ half.
- **Exact mean for this model** (`exactMean()`): the chance P(k→j) that k uniform picks among N hit j distinct
  values is built up pick by pick (occupancy recursion: from j occupied, the next pick lands in an occupied
  slot with chance j/N). The distribution after k picks is P(k→·), so one pass gives every row. Then
  E_k = (1 + Σ_{j<k} P(k→j) E_j) / (1 − P(k→k)). O(N²) time, O(N) memory; used for N ≤ 3,000.
- **Section 3 range:** T/N for large N is Σ_{k≥2} Exp(rate C(k,2)), simulated 20,000 times to k = 400 with the
  tail's mean (2/400) added. Quantiles: 5% 0.79, median 1.75, 95% 4.12 (mean 2).
- **Both parents:** Chang (1999), Adv. Appl. Prob. 31:1002–1026: T_MRCA/log₂N → 1, T_IAP/log₂N → 1.77 in
  probability. The share of ancestors of everyone at the IAP tends to 1 − ρ where ρ = e^(−2(1−ρ)), ρ ≈ 0.2032
  (extinction probability of a Poisson(2) branching process).

### Numerics
- Section 1 builds generations until the lines meet (cap 4,000). Layout: each older row is ordered by the
  mean slot of a woman's daughters (highlighted daughters first); highlighted mothers take the free slot
  nearest that position, the rest fill the remaining slots in order. This keeps lines straight and changes
  nothing about who is related. When rows are closer than 9 px, faint links and off-line women are hidden.
- Section 2 tracks only the count k with a stamp array for distinct picks; with two lines left, the wait is
  drawn in one step as Geometric(1/N). Cost per run is about N + (a few N) picks, so 1,000 runs at N = 10,000 take
  about a second.
- Section 4 skips children with empty sets; N = 5,000 takes about 0.15 s per run.

### Checks run
- Exact pair mean: `exactMean(N, 2)` = N for N = 10 and 100 (to 1e−13).
- 20,000 runs each (4,000 for N = 1,000): mean T = 17.51 ± 0.07 vs exact 17.50 (N = 10; coalescent 18);
  97.03 ± 0.37 vs 96.97 (N = 50; 98); 398.1 ± 1.5 vs 396.5 (N = 200; 398); 1990 ± 17 vs 1996 (N = 1,000).
  SD 10.1 / 52.9 / 217 / 1100 vs coalescent 10.8 / 53.8 / 215 / 1077. Last-two share 0.551 / 0.511 / 0.507 / 0.505
  (theory N / 2N(1 − 1/N) = 0.556 / 0.510 / 0.503 / 0.501).
- Both parents (60 / 20 / 6 runs): MRCA 6.95 / 10.55 / 13.0 vs log₂N 6.64 / 9.97 / 12.29 for N = 100 / 1,000 / 5,000;
  IAP 14.2 / 21.5 / 25.2 vs 1.77·log₂N 11.8 / 17.6 / 21.8 (the 1.77 is a limit; finite N runs a few generations
  later, matching the Wikipedia example of 24–25 generations for N = 4,000); share of ancestors of all at the IAP
  0.808 / 0.797 / 0.797 vs 0.797.

### Real-world figures on the page
- Mitochondrial Eve about 100,000–230,000 years ago (range of published estimates, Wikipedia infobox);
  Y-chromosomal Adam about 160,000–300,000 years ago (estimates published 2014–2015, Wikipedia).
- Rohde, Olson & Chang (2004), Nature 431:562–566: with geography and migration, the common ancestor of all
  living humans perhaps only a few thousand years ago.

### Limitations
- Constant population size, random mating, no geography, non-overlapping generations, equal chances to be a
  parent. Section 3's calculator is a what-if: real dates come from mutation counts and mutation-rate
  calibration, not from 2N × generation time.

---

## 12. Epidemics (`epidemics`)

### Model
- **SIR** (Kermack & McKendrick 1927), well mixed, closed population, permanent immunity. γ = 1/7 per day
  (mean 7 sick days, exponential), β = R₀·γ. Vaccinated people start immune (s₀ = 1 − v).
- **Section 1 (town of 400):** exact stochastic simulation (Gillespie). Rates: infection β·S·I/N, recovery γ·I.
  Infected person = uniform random susceptible (swap-remove list), infector = uniform random infected (only for
  the drawn line), recovering person = uniform random infected. The animation advances 0.4 day per 40 ms frame.
  Dashed lines: the SIR equations from the same start (1 case, s₀ = (N − vaccinated − 1)/N).
- **Section 2 (1,000 runs, N = 1,000):** final size only, so the embedded jump chain is used: next event is an
  infection with chance R₀·S/N ÷ (R₀·S/N + 1). "Took off" = more than 5% of the town infected.
- **Sections 3–4:** the SIR equations in shares, RK4 with dt = 0.05 day; section 3 starts at i₀ = 10⁻⁴.
  Section 3's hospital limit (8% sick at once) is illustrative.

### Theory shown
- Final size (i₀ → 0): z = s₀(1 − e^(−R₀z)), solved by Newton from z = s₀ (`finalSize()`); 0 if R₀s₀ ≤ 1.
- Peak share infected (s₀ ≈ 1, i₀ ≈ 0): 1 − (1 + ln R₀)/R₀ (from the invariant i + s − ln(s)/R₀).
- Herd immunity threshold 1 − 1/R₀; overshoot = z − (1 − 1/R₀).
- Early extinction: with exponential infectious periods, each case's offspring count is geometric with mean R₀,
  so the extinction chance from one case is 1/R₀ for R₀ > 1 (smallest root of q = 1/(1 + R₀(1 − q))).
  Conditioned on extinction, the process is a branching process with mean 1/R₀, so the mean total size of a
  fizzled outbreak is R₀/(R₀ − 1); for R₀ < 1 the mean of all outbreaks is 1/(1 − R₀).
  (With a fixed infectious period the offspring are Poisson and the extinction chance differs; noted, not shown.)

### Checks run
- ODE: final share 0.58281 / 0.89264 / 0.98017 vs z for R₀ = 1.5 / 2.5 / 4 (agree to 5 decimals); peak (daily
  samples) 0.06302 / 0.23328 / 0.4033 vs 0.06302 / 0.23348 / 0.40343.
- Jump chain, 20,000 runs at N = 1,000: took off 0.3387 / 0.5059 / 0.6580 vs 0.3333 / 0.5 / 0.6667 for R₀ = 1.5 / 2 / 3
  (SE ≈ 0.0034); size of those that took off 0.5729 / 0.7958 / 0.9401 vs z 0.5828 / 0.7968 / 0.9405 (finite N pulls
  R₀ = 1.5 slightly down); fizzled mean 3.00 / 2.05 / 1.51 vs 3 / 2 / 1.5. N = 10,000, R₀ = 2 (4,000 runs): 0.5025, 0.7968.
- R₀ = 0.8: mean of all outbreaks 4.4 people in the town of 400 (1/(1 − R₀) = 5 for an infinite population;
  depletion and the 5% cut make it smaller); 1.2% exceeded 50 people in the town of 1,000.
- Gillespie town, R₀ = 2.5, 300 runs: 60.7% took off (theory 60%), mean size of those 89.2% (z for s₀ = 399/400: 89.0%).
- Town with 60% vaccinated, R₀ = 2.5 (R = 1): mean 7.6 extra infections over 2,000 runs, largest 112.

### Limitations
- Homogeneous mixing; no exposed (latent) stage, age structure, geography, superspreading, waning immunity,
  births or deaths. Real R₀ values vary by place and time; the disease buttons use the middle of the ranges in
  Wikipedia's Basic reproduction number table (measles 12–18 → 15; smallpox 3.5–6 → 4.75; COVID-19 ancestral 2.9;
  1918 flu 2; Ebola 2014 1.8; seasonal flu 1.3; chickenpox 10–12 → 11; polio 5–7 → 6).

---

## 13. Radioactive dating (`radioactive-dating`)

### Model
- **Section 1:** each atom gets a lifetime −ln(u)/ln 2 half-lives (u uniform on (0, 1)), i.e. exponential with
  half-life 1. The animation advances 0.03 half-life per 40 ms frame and shows atoms whose lifetime has passed
  (yellow flash for 0.12 half-life after decay). Drawn on a canvas (up to 10,000 atoms); colours are read from
  the CSS variables each frame so dark mode works. The "share decayed in each half-life" card uses the counts
  alive at whole half-lives: 1 − N(k+1)/N(k).
- **Section 2:** a fresh sample would give n₀ carbon-14 atoms (slider, log scale 100 to 1,000,000). The count
  left at age t is Binomial(n₀, p), p = 2^(−t/5730) (`binom()` as in § 10: exact geometric skips when n₀p < 30,
  normal approximation otherwise). Estimate t̂ = 5730·log₂(n₀/n); n = 0 counts as "too old to date".
  Delta-method spread: (5730/ln 2)·√((1 − p)/(n₀p)).
- **Section 3:** t = (T/ln 2)·ln(1 + D/P), with D/P divided by the argon branching fraction 0.1041 for K–Ar.
  The ratio slider is log scale, 10⁻⁶ to 10, 7,000 steps. The famous-sample buttons set the exact ratio for the
  quoted age (kept until the slider is moved), so the displayed age is exact rather than slider-rounded.

### Constants (Wikipedia, checked)
- Carbon-14 5,730 years (the page also gives the current value 5,700 ± 30 and Libby's 5,568 used for
  "conventional" ages). Practical limit about 50,000 years.
- Potassium-40 1.266 × 10⁹ years; 89.59% decays to calcium-40, so 10.41% gives argon-40. Wikipedia's K–Ar
  formula t = 1.808 × 10⁹ ln(9.607·Ar/K + 1) implies T = 1.253 × 10⁹; the page's own half-life gives 1.826 × 10⁹,
  a 1% difference. We use 1.266 × 10⁹ throughout.
- Uranium-238 4.47 × 10⁹; uranium-235 7.10 × 10⁸; rubidium-87 4.923 × 10¹⁰ years.
- Examples: Jack Hills zircon 4,404 ± 8 Myr; age of Earth 4.54 ± 0.05 Gyr (Patterson 1956: 4.55 ± 0.07);
  Lucy's bracketing ash 3.22 and 3.18 Myr (argon–argon); fluorine-18 109.7 min; americium-241 432.6 years.

### Checks run
- 100,000 lifetimes: left after 1 / 2 / 3 / 5 half-lives 0.4975 / 0.2485 / 0.1222 / 0.0308 (theory 0.5 / 0.25 / 0.125 /
  0.03125); share decaying in half-life 1 / 2 / 3 / 5 / 7 = 0.5025 / 0.5005 / 0.5082 / 0.4910 / 0.5168 (memoryless);
  mean lifetime over six runs 1.4406 (theory 1/ln 2 = 1.4427; single-run SE 0.0046).
- Counting, 20,000 repeats: (age, n₀) = (12,000, 10⁴): mean 12,000, SD 149 vs 149; (12,000, 4 × 10⁴): 74 vs 75;
  (30,000, 10⁶): 50 vs 50; (5,730, 10³): 5,732, 260 vs 261; (50,000, 10⁵): 50,016, 540 vs 537. The estimator's small
  bias (from the log) is far below the spread.
- Round trips age → ratio → age exact to 6 significant figures for U-238 (4.404 Gyr, ratio 0.9796), K–Ar (3.2 Myr,
  Ar/K 1.825 × 10⁻⁴), U-235 and Rb-87 (1 Gyr).

### Limitations
- No calibration curve for carbon-14 (real ages need it), no contamination, no counting background.
- Rock clocks assume no daughter at the start and a closed system; real methods use isochrons, concordia
  (U–Pb) or step-heating (Ar–Ar) to avoid these assumptions.

---

## 14. Population growth (`population-growth`)

### Model
- **Section 1 (colony):** exact stochastic logistic birth–death process (Gillespie, `bdStep()`). Births b·N with
  b = r + d, deaths d·N + r·N²/K with d = 0.1 per hour, so the mean drift is r·N(1 − N/K). N₀ = 4. r slider 0.3–2.1
  per hour (2.1 ≈ E. coli's 20-minute division), K 100–2,000. Animation: tEnd/300 hours per 40 ms frame, where tEnd
  is 1.35 × the deterministic time to 99% of K (at least 8 h). Dashed: N₀e^(rt) and K/(1 + (K/N₀ − 1)e^(−rt)).
- **Drawing only:** cell radius DR·√(0.6/K) so K cells fill most of the dish; a daughter is put in a free cell of
  a coarse occupancy grid (spacing 1.9 radii) next to its parent, else next to other random cells, else anywhere
  free. Positions never feed back into the rates. Canvas colours are read from the CSS variables on every draw.
- **Section 2:** pond of 32 × 32 squares filled outwards from the middle (distance + jitter order); covered share
  2^(d − 30). Doubling time ln 2 / ln(1 + p/100) vs the rule of 70.
- **Section 3:** years each billion was reached (UN via Wikipedia, World population: 1804, 1927, 1960, 1974, 1987,
  1999, 2011, 2022). Average growth between milestones (b/a)^(1/years) − 1. What-if line 8 × (1 + g)^(year − 2022).
  UN 2024 projection: peak about 10.3 billion around 2084 (Wikipedia, Projections of population growth); only the
  peak point is drawn, joined to 2022 by a dotted line (a sketch, not the UN curve).
- **Section 4:** Lotka–Volterra x′ = (α − f)x − βxy, y′ = δxy − (γ + f)y with α = 0.6, β = 0.03, γ = 0.65,
  δ = 0.01625 per year (thousands; balance point 40, 20; small-swing period 2π/√(αγ) = 10.06 years). Trapping f
  0–0.4. RK4, dt = 0.01 year, 80 years, sampled every 0.05 year; 40 years shown in the time chart, all 80 in the
  phase loop. Cycle length = mean spacing of hare peaks; averages integrated (trapezoid) between first and last peak.

### Checks run
- Linear birth–death (K = 10⁹, r = 0.7, N₀ = 4, 12,000 runs): mean at 5 h 132.9 ± 0.7 vs 4e^3.5 = 132.46.
- Logistic, K = 500, r = 0.7 (3,000 runs): mean 56.4 / 161.6 / 314.7 / 429.0 / 477.2 at t = 4 / 6 / 8 / 10 / 12 h
  (SE 0.5–1.4). The deterministic logistic gives 58.5 / 174.9 / 342.8 / 449.2 / 486.4: the mean colony lags because
  of early randomness. Random-start theory: each founder's line → W = 0 with chance d/b = 1/8, else Exp(mean b/r = 8/7)
  (linear birth–death limit of N·e^(−rt)); averaging the logistic with N₀ replaced by ΣW (200,000 draws) gives
  56.9 / 163.3 / 318.5 / 431.9 / 479.7, within 1–3 SE (the rest is fluctuation in the crowded phase). At 30 h: 499.2.
- Rule of 70: exact 69.66 / 35.00 / 23.45 / 14.21 / 10.24 / 7.27 years at 1 / 2 / 3 / 5 / 7 / 10%; rule-of-70 error
  +0.5 / 0 / −0.5 / −1.5 / −2.4 / −3.8%.
- Lotka–Volterra: invariant δx − γ ln x + βy − α ln y drifted 1.4 × 10⁻¹¹ over 80 years from (70, 10). Whole-cycle
  averages 39.997 / 20.000 (theory 40 / 20); with f = 0.3: 58.461 / 10.000 (theory 58.462 / 10). Period from
  (41, 20): 10.07 years (theory 10.06; sampled at 0.05 year); from (70, 10): 10.7 years (large swings are slower).
- Section 3: 1960–1974 2.08% a year, 2011–2022 1.22%; at 2.1% from 2022, 40.5 billion in 2100.

### Facts on the page (Wikipedia, checked 2026-12-10)
- E. coli "as little as 20 minutes" (Escherichia coli). Thomas Austin released "at least 13" wild rabbits in October
  1859, fastest recorded mammal spread (Rabbits in Australia). D'Ancona's Adriatic catches and the Hudson's Bay
  lynx–hare data (Lotka–Volterra equations). No cycle length is quoted for the real lynx data (not on those pages).

### Limitations
- Logistic crowding is a simple straight-line brake; real cultures have a lag phase, a death phase and nutrient
  dynamics. Section 3 is milestones, not yearly data. Lotka–Volterra has neutral cycles (any start gives its own
  loop, no damping), no prey limit and no noise; real lynx–hare cycles also depend on the hares' food.

## 15. Chemical equilibrium (`chemical-equilibrium`)

### Model
- **Sections 1 and 3:** 2D hard discs (radius 4.5, box 400 × 300, mass 1) doing A₂ + B₂ ⇌ 2 AB. Energies are in units of
  RT at 300 K, T in units of 300 K; each velocity component has variance T·S² (S = 100). Time step 0.006 s. An
  approaching, overlapping pair is wound back to contact, collided, and moved on (`collide()`).
- **Reaction rule:** ε = g_n²/4S² (head-on energy, reduced mass 1/2). A₂ + B₂ reacts if ε ≥ E_a, leaving with
  ε − ΔE. AB + AB reacts with probability 1/2 if ε ≥ E_a − ΔE, leaving with ε + ΔE. Tangential velocities are kept.
  The flux of collisions in ε is ∝ e^(−ε/T) in 2D and the two moves are inverses, so detailed balance holds exactly,
  with K = [AB]²/([A₂][B₂]) = 4e^(−ΔE/T). The factor 4 is the real symmetry-number factor (the 1/2 above).
  E_a is raised to max(E_a, ΔE, 0). Equal A₂ and B₂ gives AB share 1/(1 + e^(ΔE/2T)).
- **Thermostat:** Andersen; each disc gets a fresh Maxwell velocity at 3 per second (at 0.5 the heat
  released by the reaction warmed section 1 enough to show 15.7% over the barrier instead of 13.5%).
- **Section 1:** 120 + 120 discs; histogram of ε (0.5 kJ/mol bins) with theory curve; stats reset when a slider moves.
- **Section 2:** Arrhenius only, e^(−E_a/RT) relative to 25 °C, catalyst −15 kJ/mol. The √T of the collision
  frequency is left out.
- **Section 3:** two 160-disc boxes, E_a = 5 kJ/mol (2.5 with catalyst), ΔE −7.5 to +5 kJ/mol.
- **Section 4:** well-stirred A + B ⇌ C, Gillespie (`gillespie()`). k_f(300 K) = 0.002 per s, E_a = 30 kJ/mol,
  K(300 K) = 0.01, ΔH = −20 kJ/mol, catalyst × 5 on both. Dashed line: root of C = (K/V)(a − C)(b − C).

### Checks run
- All A₂ (no reaction), 240 discs, 60 s: share with ε ≥ E_a 0.1328 / 0.3693 / 0.0183 vs e^(−E_a/T) = 0.1353 /
  0.3679 / 0.0183 at (T, E_a) = (1, 2), (2, 2), (1, 4); 57,000–81,000 collisions each.
- Collision rate: 960 /s (T = 1), 1,348 /s (T = 2). Enskog 2D value, χ = (1 − 7η/16)/(1 − η)², N(N − 1)/2 pairs:
  1,010 and 1,428. First-order wall correction (1 − P·d/πA = 0.966): about 975 and 1,380. The remaining 2% was not
  pinned down (higher-order wall and finite-size effects are the likely cause; the time step misses ~0.2%).
- Thermostat off, 30 s, 536 forward and 468 backward reactions: kinetic + chemical energy unchanged to ~1e-13.
- Equilibrium AB share (160 discs, 40 s settle, then 200 s; from reactants / from AB):
  (T 1, ΔE −1) 0.634 ± 0.004 / 0.622 ± 0.006 vs 0.6225; (1, −3) 0.824 / 0.816 vs 0.818;
  (1, +2) 0.272 / 0.265 vs 0.269; (2, −3) 0.679 / 0.678 vs 0.679.
- Section 1 while reacting (20 boxes, first 8 s): 14.0% of collisions over the barrier vs 13.5% (leftover heating).
- Section 4, 4,000 samples 5 s apart: mean C 100.22 / 140.97 / 55.05 (SE 0.09) vs exact master-equation mean
  100.11 / 140.86 / 55.19 at (T, V) = (300, 1), (300, 0.25), (360, 1).

### Facts on the page (Wikipedia, checked 2026-12-10)
- Arrhenius 1889; Le Chatelier 1884; iron catalyst and removal of ammonia (Haber process); four O₂ per haemoglobin;
  Q10 about 2–3 in most biological systems; converter not fully effective until warm.

### Limitations
- Flat discs, one size and mass for all species, no rotation or vibration, no orientation rule except the 1/2 for
  AB + AB. Barriers are far lower than typical real ones so reactions are visible. Small boxes fluctuate.
  Section 4 has no positions and treats A + B → C without the third body a real association often needs.

## 16. Doppler effect (`doppler`)

### Model
- **Section 1:** crests are circles of radius c(t − t_e) about the emission point; c = 100 px/s, one crest per 0.4 s.
  Arrivals are found by the sign change of (distance − radius), interpolated within the step (`step1()`). The formula
  card is f′/f = (1 − u_L·n/c)/(1 − u_S·n/c), n from emission point to listener, averaged over the two crests timed.
- **Section 2:** c = 343 m/s, source on a straight road at distance d. The emission time solves
  c(t − t_e) = √((v t_e)² + d²) in closed form (`emitTime()`); the audio is the source waveform sampled at t_e
  (`render()`), so the shift comes from timing alone. Amplitude ∝ (d + 15)/(r + 15), a softened 1/r so that it stays
  audible. Siren: 435 / 580 Hz, 0.55 s each, plus a quarter-strength third harmonic.
- **Section 3:** λ′ = λ√((1 + β)/(1 − β)); transverse λ′ = γλ. Colours: Bruton's approximation, black outside
  380–750 nm.

### Checks run
- Section 1, (source Mach, listener Mach) = (0, 0), (0.5, 0) on and off axis, (0, 0.3), (0.4, −0.3), (0.3, 0.2):
  timed vs formula agree to < 0.01%.
- Section 2, steady tone, zero crossings in 50-cycle windows vs the mean of dt_e/dt × f₀: largest difference 0.0001%
  at (km/h, d) = (20, 8), (100, 8), (300, 8), (900, 30). End frequencies approach f₀/(1 ∓ v/c).
- Section 3: 432.7 and 649.1 nm at β = ∓0.2; factor(β)·factor(−β) = 1.

### Facts on the page
- Doppler 1842, Buys Ballot 1845, 51 Pegasi b about 56 m/s, Andromeda about 300 km/s: from background knowledge, not
  re-read against the sources. The six Wikipedia links returned HTTP 200 on 2026-12-10.

### Limitations
- Still air, no ground reflection or absorption, no convective amplification. Section 2 is subsonic only. The wave
  picture is two-dimensional. Screen colours cannot reproduce spectral colours.

## 17. Wave interference (`wave-interference`)

### Model
- **Section 1:** y = sin 2π(x/200 − t) plus b·sin(2π(x/200 ∓ t) + φ); sum amplitude √(1 + b² + 2b cos φ) when both
  travel the same way.
- **Section 2:** 2-D scalar wave equation, leapfrog, (cΔt/Δx)² = 0.25, grid 320×200 plus a 48-cell absorbing margin
  with damping σ = 0.12 (depth/48)³ (`makeTank()`). Sources are additive (soft) point sources, amplitude ramped over
  100 steps; period 2λ steps. Calm lines are drawn from theory only: sign changes of cos(Δ/2),
  Δ = φ + 2π(r_A − r_B)/λ (`delta()`).
- **Display only:** brightness is scaled by √(distance + 20) from the source midpoint so far ripples stay visible.
  "Average strength" is the square root of an exponential average of u² (time constant one period).
- **Section 3:** two Web Audio sine oscillators, 440 Hz and 440 + Δf; the plot is the min and max of their sum in each
  pixel column.

### Checks run
- Single source, zero crossings along a ray: λ measured 13.91, 21.94, 39.77 cells for 14, 22, 40.
- √r × amplitude along the ray (30 to 240 cells): within 0.5% and 0.7% of its mean at λ = 14, 22; 11% at λ = 40
  (reflection from the margin; σ ∝ depth² gave 17%).
- Energy minima on an arc of radius 200 (±27°) vs predicted calm directions, (λ, d, φ) = (22, 60, 0), (14, 60, 0),
  (30, 100, 0), (22, 60, 90°): largest difference 0.45°; energy at the minima below 0.05% of the arc's maximum.
- Section 1 sum amplitude matches the formula (to 1e-11); opposite directions give nodes every λ/2.
- Beats: envelope nulls per second = Δf for Δf = 1, 3, 6, 12.

### Facts on the page
- Young, early 1800s, and the uses cards: from background knowledge, not re-read against the sources.

### Limitations
- No dispersion or friction (unlike real water ripples), small grid dispersion at short λ, some reflection at long λ.
  The two soft sources do not scatter each other's waves.

## 18. Algorithm race (`algorithm-race`)

### Model
- **Sorting:** `tracer()` holds one list and counts comparisons and writes into it; each algorithm in `SORTS` runs to
  completion on a copy of the same input and logs every operation. The race replays the logs, one operation per lane per
  tick, so finish order is the order of (comparisons + writes). A swap is two writes. Merge sort's copies into its
  buffer are not counted.
- **Versions:** bubble sort with early exit; selection sort swaps only if needed; top-down merge sort; Lomuto quicksort
  with a random pivot, recursing into the smaller side; bottom-up-built max-heap heapsort.
- **Growth chart:** comparisons only, n = 16 to 2048; mean of 20 lists below n = 200, 5 below 600, 1 above.
- **Pathfinding:** 31 × 21 grid, 4 neighbours; entering a plain cell costs 1, mud 5. `search()` stops when the goal is
  taken off the waiting list. Greedy and A* use the Manhattan distance (admissible and consistent here). A* breaks
  ties on f by smaller h, then oldest. Depth-first tries east, south, west, north.

### Checks run
- 2,000 lists (length 0 to 80, half with only 5 distinct values): all six sorted correctly, and replaying each log
  reproduced the result. Selection comparisons = n(n−1)/2; bubble writes = 2 × inversions; insertion writes =
  inversions + number of elements moved. No exceptions.
- n = 100, 4,000 random lists, mean comparisons ± standard error: quicksort 648.0 ± 0.9 vs 2(n+1)Hₙ − 4n = 647.9;
  merge sort 541.72 ± 0.09 vs the exact recurrence 541.84.
- 1,000 random maps (25% wall, 20% mud, 957 solvable): Dijkstra and A* cost, and breadth-first move count, always
  equalled a separate repeated-relaxation solver; all five agreed on reachability and returned valid paths.
  A* explored 102 cells on average, Dijkstra 235.

### "Which sort would you actually use?"
- 30 lists each of sizes 10, 20, 50, 200, 1000 for random, nearly sorted, sorted, backwards and four-value input.
  Fewest steps: insertion (nearly sorted; ties bubble when sorted), quicksort (random, 10 and 20), merge (most others),
  insertion (four values, 10). Fewest writes: selection. Heapsort never won.
- 20,000 lists (length 2 to 41, all five kinds): insertion never used more comparisons or writes than bubble.
- Smallest item last, n = 200: bubble 20,298 steps, insertion 597.

### Facts on the page
- Wikipedia (Timsort, Introsort, OSPF, A*, Breadth-first search, Bubble, Selection, Merge sort, Heapsort): links
  checked 2026-12-10.

### Limitations
- Step counts, not running times: no caches, branch prediction or constant factors.
- Quicksort's two-way split is slow with many repeated values; library versions use three-way or other splits.
- Depth-first and greedy results depend on neighbour order and tie-breaking.

## 19. Seasons and eclipses (`seasons-eclipses`)

### Model
- **Sunlight (`sunDay()`):** sin δ = sin ε sin λ; half-day H = acos(−tan φ tan δ), clamped; daily mean
  Q = (S/π)(a/r)²(H sin φ sin δ + cos φ cos δ sin H), S = 1361 W/m². λ against date from Kepler's equation
  (`lamAt()`), with the March equinox fixed at day 78.6 of a 365-day calendar.
- **Eclipses (`moons()`):** mean new and full moons (Meeus, *Astronomical Algorithms*, ch. 49 mean terms);
  F = 160.7108° + 390.67050284°·k; β = i sin F. Solar if |β| < 1.55°, umbral lunar < 1.00°, penumbral < 1.58°.
- **Precession:** pole on a circle of radius 23.4393° about the ecliptic pole, 50.29″/yr. Star positions J2000.
  Sun's longitude at perihelion 282.94° + 1.7192°/century. Constellation limits are approximate IAU boundary
  crossings of the ecliptic. Makar Sankranti: Lahiri ayanamsa 23.857° at 2000, 1.3969°/century.
- **Section 4:** midsummer (λ = 90°) Q at 65° N; global annual mean S/4/√(1−e²). The "11,000" and "22,000 years
  ago" presets are rounded orbital values from background knowledge.

### Shadows ("Who blocks whom", page section 2; later page sections moved to 3, 4, 5)
- R_sun 695,700, R_earth 6,371, R_moon 1,737.4 km; Sun fixed at 1 AU. Moon umbra length (AU - d) R_m / (R_s - R_m);
  observer-to-Moon distance D = d - R_earth; disc separation seen x km off axis: x (1/D - 1/AU). Covered share is the
  two-circle overlap area (`solar()`).
- Lunar: Earth's umbra and penumbra radii at 384,400 km, enlarged 2% for the atmosphere; Moon crosses at 3,400 km/h
  on a straight path (`lunarDraw()`).
- Checks: umbra length 373,570 km at mean distance; total spot 219 km wide at perigee; edge of totality found by
  bisection 107.06 km vs half the spot width 106.99 km; overlap area 0.4751 vs Monte Carlo 0.4756; longest totality
  104 min (real maximum about 107).
- Limitations: spot widths are measured across the shadow, not along tilted ground; side view not to scale.
- Kerala table: timeanddate.com's Kochi page, read 2026-12-10. The 2031 path crossing Kerala and Tamil Nadu is from
  web search results. The 3.8 cm/yr recession figure is from background knowledge.

### Checks run
- Eclipses 2026–2028 vs published predictions (from background knowledge): 6 of 6 solar within 1 day; all lunar
  found; 2027-02-20 classed umbral (really penumbral), 2028-01-12 penumbral (really partial).
- Means 2000–2999 per year: solar 2.411, umbral lunar 1.541, penumbral 0.917 (NASA five-millennium canon, from
  memory: about 2.38, 1.54, 0.87).
- Season lengths 92.757, 93.648, 89.843, 88.994 d. Global annual mean, numerical vs formula: 340.297 vs 340.297
  (e = 0.0167), 340.680 vs 340.676 (e = 0.05).
- Daily Q: 477.9 (65° N, June), 436.7 (equator, March), 524.2 (north pole, June) W/m².
- Closest pole approach: Thuban 2830 BC 0.20°, Polaris 2100 0.46°, Vega 13,790 4.8°.

### Facts on the page
- Hipparchus, Hays–Imbrie–Shackleton 1976, saros, 1919 eclipse, Mars: from background knowledge, not re-read
  against the sources. The six Wikipedia links returned HTTP 200 on 2026-12-10.

### Limitations
- Mean Moon (no anomaly terms), so borderline eclipses can be misclassified and dates are off by up to a day.
  Eclipse visibility by place is not computed.
- Day length ignores refraction and the Sun's size (real days are a few minutes longer).
- Section 3 holds tilt, eccentricity, ecliptic and precession rate fixed and ignores proper motion, so far dates are
  approximate. Section 4 takes the orbit values as inputs; it does not compute their history.

## 20. Pea genetics (`pea-genetics`)

### Model
- Two genes with complete dominance: colour (Y yellow, y green) and shape (R round, r wrinkled).
- Each parent passes one allele per gene, each with chance 1/2. The genes assort independently.
- A genotype is a 2- or 4-letter string; `join()` puts the dominant letter first.

### Numerics
- `expected(a, b)` pairs every gamete of one parent with every gamete of the other, so all ratios
  are counted, not typed in. Sampling uses `Math.random()`.
- χ² = Σ (seen − expected)² / expected over the kinds with non-zero expectation.
- Section 4 keeps an answer possible while every child seen so far could come from it. A kind of
  child that never appears rules nothing out: a carrier's n children all miss it with chance 1/2ⁿ.

### Checks run (2026-12-12, in the browser)
- Exact: YyRr × YyRr 9:3:3:1; Yy × Yy 1/4 green; YyRr × yyrr 1:1:1:1.
- Yy × Yy, 10⁶ children: 25.03% green (theory 25, s.e. 0.04).
- YyRr × YyRr, 4 × 10⁶ children: 9.00 : 3.00 : 3.01 : 1.00 of 16, χ² = 3.6.
- 5,000 runs of 1,000: mean χ² 3.07 (theory 3), above 7.815 in 5.1% (theory 5%).
- All 81 parent pairs, 20,000 children each: impossible kinds never appeared; largest deviation 2.9 s.e.
- Mendel's 315 / 101 / 108 / 32 against 9:3:3:1: χ² = 0.47.

### Facts on the page (checked 2026-12-12)
- Gene papers confirmed by DOI on Crossref (title and year only, full text not read):
  Bhattacharyya et al. 1990 (wrinkled, starch-branching enzyme), Sato et al. 2007 (stay-green).
- Cystic fibrosis, Labrador colour, test cross, linkage and ABO Wikipedia pages exist.
- Mendel's counts and the ABO description are from background knowledge, not re-read against a source.

### Limitations
- No linkage, mutation or gene interaction. Real seed colour and shape depend on more than one gene;
  only the two Mendel followed are modelled.
- Seed colour and shape belong to the embryo, so each pea shows its own genes; pod or flower traits
  would show a generation later.

## 21. Trig ratios (`trig-ratios`)

### Model
- Right triangle from angle and hypotenuse: opposite = h sin A, adjacent = h cos A. Each ratio is
  one side divided by another (`DEF`).
- At 0° and 90° the vanishing side is set to exactly 0, so `ratio()` returns `null` ("not defined")
  instead of a huge rounding artefact.
- Section 4 uses Pythagorean triples, so answers are exact fractions. Section 5 is the unit circle.

### Checks run (2026-12-13, in the browser)
- All 30 table entries equal the computed ratios (or are undefined where computed so), within 1e-12.
- 1,000 random angles × 1,000 triangle sizes: ratios from the sides matched to 3.3e-16 relative.
- All 270 question types contain the right answer and offer four different fractions.

### Limitations
- The graph in section 3 is clipped at 4. Angles beyond 90° appear only in section 5.

## 22. Heights and distances (`heights-distances`)

### Model
- One sighting: height = d tan θ + eye height (1.5 m).
- Two sightings s apart on a line: height = s / (cot θB − cot θA) + eye height. The page rounds both
  angles to 0.1° before using them, like a real reading.
- The car moves at constant speed from the 30° point (t = 0) to the 60° point (t = 6 s).
- Error curve: tan(θ + e) / tan θ − 1. Distance is taken as exact; eye height is left out.
- Scenes are drawn with equal horizontal and vertical scale, so on-screen angles are true.

### Checks run (2026-12-13, in the browser)
- 100,000 random set-ups with exact angles: relative error at most 7.8e-15.
- With 0.1° rounding (river 18–32 m, tower 18–40 m): worst height error 0.24 m for a 25 m step back,
  1.37 m for 3 m.
- Car: 60° at 6.000 s and the foot at 9.000 s for towers of 30, 50 and 75 m.
- The five practice answers match numerical trigonometry.

### Facts on the page (checked 2026-12-13)
- Great Trigonometrical Survey (begun 1802, measured Everest's height) and the jyā → sinus history
  checked against the Wikipedia text. The other linked Wikipedia pages were confirmed to exist.
- Eratosthenes' date and the forestry use are from background knowledge.

### Limitations
- Level ground, upright towers, straight light: no curvature or refraction.

## 23. Trig identities (`trig-identities`)

### Model
- Section 1: squares on the three sides; dividing all areas by one of them gives the three identities.
- Section 2: a recursive-descent parser (`parse()`) for numbers, A, brackets, `+ - * / ^` and seven
  functions, angles in degrees. No `eval`.
- `judge()` compares both sides every 0.5° from 0.5° to 89.5°, relative tolerance 1e-9, skipping
  non-finite values. Agreement is evidence, not proof, and the page says so.

### Checks run (2026-12-13, in the browser)
- All 16 proof lines equal their proof's first line at all 179 angles.
- The nine listed claims: six accepted, the three marked suspicious rejected.
- Seven hand-written expressions matched built-in maths; eight malformed or foreign inputs rejected.

## 24. Spin (`spin`)

Follows NCERT Class 11 Physics, chapter 6 (rotation about a fixed axis).

### Model
- Section 1: I = kMR² with k = 1 (ring), 1/2 (disc), 2/5 (solid ball). Constant torque for 4 s,
  so ω = τt/I and θ = τt²/2I in closed form. Drawn 5 times slower to avoid wagon-wheel aliasing.
- Section 2: massless 1 m rod, two 0.5 kg point beads; I = 0.5[(d−a)² + (d+a)²] for beads at ±d and
  axis offset a. Each setting gets the same angular impulse J = 0.1 N m s, ω = J/I.
- Section 3: flywheel as a disc, cord pull of 2 m; defaults are Example 6.12.
- Section 4: I = 1.2 + 2·3·r² for hands at radius r; L fixed at the value for 40 rev/min, r = 0.8 m.
  Moving the weights is treated as internal, friction-free. The "textbook case" button sets I to 2/5
  (Exercise 6.12).
- Section 5: centre of mass from 11 m, 3 m/s upward, entry at 1 m, so the flight lasts 1.767 s.
  L = 40 kg m²/s, I from 14 (straight) to 4 kg m² (tucked), changing over 0.15 s. These are
  illustrative values, not measurements of a diver. Clean entry: within 30° of head first after
  between 1 and 2 turns. Angle integrated in steps of at most 2 ms.
- Section 6: free particle, m = 1 kg; L = m(x v_y − y v_x).

### Checks run (2026-12-13, in the browser)
- Monte Carlo Σmr²/MR², 2×10⁶ points: ball 0.40019 ± 0.00019, disc 0.49969 ± 0.00020, ring 1.00000.
- Wheel stepped with h = 1 µs: work 50.000 J, kinetic energy 50.000 J, α = 12.5 rad/s².
- Chair: ∫2mω²r dr from 0.2 to 0.8 m = 110.5396 J = change in L²/2I.
- Textbook button: I ratio 0.4002, 99.95 rev/min (slider step 1 mm).
- Dive with no tuck: 289.282° stepped and L·T/I. Tucking at 0.2 s, a clean entry needs a tuck of
  0.59 to 0.73 s.
- Straight line, 1,000 random cases: L = mvd and area per second = vd/2 to 1e-14.

### Limitations
- No friction or air resistance; point masses for the hands and beads; rigid diver shapes.

## 25. Balance (`balance`)

Follows NCERT Class 11 Physics, chapter 6 (torque, equilibrium of a rigid body). g = 9.8 m/s².

### Model
- Door: width 0.9 m, 20 kg, I = Mw²/3 about the hinge, no friction. τ = rF sin θ is constant because the
  push keeps its angle to the door; after time t the door has turned τt²/2I (stopped at 150°).
- See-saw: a plank pivoted at its centre, so only the riders have torque. It is drawn level when the net
  torque is within half a step (5 mm) of the right rider's position. The tilt is a drawing, not dynamics.
- Metre stick: torques about the knife edge in g cm, with the stick's weight at 50 cm. The balance point
  is the centre of mass. Drawn level within 0.051 cm × total mass. Defaults are Exercise 6.16 (66 g).
- Couple: 2 kg, 1 m rod, I = ML²/12, forces at right angles to the rod for 1.5 s, stepped with 1 ms
  semi-implicit Euler (F = ma for the centre, τ = Iα about it). "Both the same way" is the contrast case.
- Ladder at rest (Example 6.9): N = mg, F = F₁ = mgd/2h, F₂ = √(N² + F²).
- Ladder sliding (beyond the chapter): angle q from the floor, wall frictionless, floor friction μN with
  the same μ for static and sliding. q̈ (L/3 − μ(L/2) sin q cos q) = −(g/2) cos q + μ sin q (g − (L/2) q̇² sin q),
  N = m(g + (L/2)(q̈ cos q − q̇² sin q)). It slips when d/2h > μ. Stepped at 0.1 ms; stopped when the wall
  force reaches zero, because the motion after that needs a different model.

### Checks run (2026-12-13, in the browser)
- Door: 10⁴ random cases, rF sin θ vs r × F to 2e-14 N m; 1 s push stepped at 10 µs, work 23.704 J,
  kinetic energy 23.704 J.
- Stick: Exercise 6.16 balance point 45.0 cm; 10⁴ random loadings, net torque at the computed point < 2e-11.
- Couple: 1,000 random cases, total torque about a random point = F × separation to 4e-16 N m. Stepped rod
  turned 1.621 rad (formula 1.620), centre moved 0.
- Ladder: 1,000 random cases, force and torque sums < 7e-13. Example 6.9: F₁ = 34.65 N, F₂ = 199.04 N, 79.97°.
- Frictionless slide from d = 1 m and 2 m: leaves the wall at sin q / sin q₀ = 0.6665 (theory 2/3), energy
  drift under 1e-4. With μ = 0.3 from d = 2.5 m: mechanical energy lost 8.73 J, friction work 8.72 J.

### Limitations
- Rigid bodies, point riders, no friction at hinge or pivot, no air resistance. The ladder carries no
  climber, and real feet grip differently when still and when sliding.

## 26. Centre of mass (`centre-of-mass`)

Follows NCERT Class 11 Physics, chapter 6 (sections 6.2 to 6.4 and centre of gravity). g = 9.8 m/s².

### Model
- Masses: R = Σmᵢrᵢ / Σmᵢ. Presets: Example 6.1 (equilateral triangle, side 0.5 m) and Exercise 6.2 (HCl,
  1.27 Å, mass ratio 35.5).
- Shapes: uniform thin plates. Polygons use the shoelace centroid; a disc (radius R) with a hole (radius r,
  centre at d) has x = −d r²/(R² − r²). Circles are drawn as 90-sided polygons. The hung shape is a damped
  pendulum (θ̈ = −30 sin(θ − θ₀) − 4 θ̇) toward the angle with the centre below the pin. The damping is
  for the picture, not a real period. The plumb line is stored once it has settled.
- Throw: two point masses on a light 1 m rod, moved under gravity in 1 ms steps with a RATTLE-style
  constraint (positions corrected along the old rod direction, weighted by 1/m; relative velocity along the
  rod removed). A burst removes the constraint and applies equal and opposite impulses μ × 3 m/s along x,
  μ the reduced mass. The centre of mass is computed from the two balls; the grey parabola is analytic.
  It stops when either ball touches the ground.
- Trolley (Exercise 6.3): X_trolley = X − m(s − L/2)/(M + m), L = 4 m, X = Vt. The picture follows X and
  the floor scrolls.
- Radium-226 decay: Q = 4.871 MeV shared in the inverse ratio of mass numbers 222 and 4 (non-relativistic).
- Binary stars: circular orbits 1 AU apart, T = 1/√(m_A + m_B) years with masses in Suns.
- Truck (beyond the chapter): 5 t with centre 1 m high plus a point load, track 2 m, one rigid block, no
  sliding. Tips when tan(tilt) > (track/2)/h. The fall is a point-pendulum about the edge, for illustration.

### Checks run (2026-12-13, in the browser)
- Masses: 10⁴ random triples, Σm(r − R) within 2e-13. Example 6.1: (0.2778, 0.1925) m. HCl: 1.235 Å from H,
  0.035 Å from Cl.
- Shapes: centres agree with a 2 mm grid integration of the inside test (L: 0.8333, 0.8333; holed disc:
  −R/6; bent strip 0.7123, outside the material). 1,200 random pins: centre below the pin to 2e-13 px.
- Throw: 500 random throws (250 burst at the top), centre of mass vs parabola < 1e-12 m before and after the
  burst; rod length error 2e-15 m, energy drift 3e-14 (relative), rod angle vs ωt < 1e-3 rad.
- Trolley: 10⁴ random cases, mass-weighted position equals X to 2e-15 m.
- Decay: alpha 4.785 MeV, radon 0.086 MeV, speeds in ratio 55.5. Sun and Jupiter at 5.204 AU: centre
  742,700 km from the Sun's centre.
- Truck: 10⁴ random loads, the line from the centre at the tipping angle meets the edge to 5e-16 m.
- Source links opened and checked against the card text (all on Wikipedia).

### Limitations
- Point masses, a massless rod, no air resistance or friction. Real vehicles lean on their springs and tyres
  and topple at a smaller angle than the rigid block here. The 28° bus test is on a whole loaded bus, not on
  a truck like this one.

## 27. 3D arrows (`cross-product`)

Follows NCERT Class 11 Physics, chapter 6 (vector product, angular velocity, torque and angular momentum,
and the wheel-on-a-string activity). g = 9.8 m/s², world axes right-handed with z up.

### Model
- Views: orthographic projection, turned by azimuth and elevation. No libraries.
- Cross product: by components. Section 1 keeps a and b in the floor plane; Example 6.4 is a preset.
- Spinning body: v = ω × r for a point at any distance and height, with the origin movable along the axis.
- Particle: 1 kg, F = −kr (k = 0.5 N/m), 0.6 N straight down, or none. Velocity Verlet, 2 ms steps.
- Lopsided body: two 0.5 kg balls at ±0.5 m on a light rod at a chosen angle to the axle, optionally with a
  mirror-image pair. L = Σ r × mv about the centre; the axle supplies τ = ω × L.
- Wheel: symmetric top with one point fixed, 2 kg, radius 0.3 m, I₃ = mR², I₁ = I₃/2 + md². State is the
  axle direction n and angular momentum L: ṅ = L × n / I₁, L̇ = d n × (−mg ẑ). RK4, 1 ms steps.
- Precession (beyond the chapter): with a level axle, Ω = mgd / L is exact if L is given the extra vertical
  part I₁Ω at the start. Released from rest the axle bobs (nutation); the lowest dip below level is asin u with
  L² u = 2 I₁ mgd (1 − u²).

### Checks run (2026-12-13, in the browser)
- Cross product: 10⁴ random pairs, a·(a × b) and b·(a × b) < 5e-14, |a × b| − ab sin θ < 3e-13.
  Example 6.4: (7, −1, −5).
- v = ω × r against a finite difference of position, 1,000 points: < 2e-8 m/s.
- Particle, 10 s: change in L − ∫τ dt < 1e-11; with the central pull L changed by < 1e-14.
- Lopsided body, 1,000 cases: dL/dt (finite difference) − ω × L < 2e-10 N m.
- Wheel, 20 s runs: exact start at 3 turns/s circles at 0.86651 rad/s (mgd/L = 0.86651), dip < 1e-12°.
  Released: dip 3.9353° (formula 3.9353°), 8 turns/s 0.5555° (0.5555°), 0.5 turns/s at 5 cm 27.348° (27.348°).
  L along the axle, vertical L and energy all conserved to better than 2e-7.
- Nutation period at 8 turns/s: 0.09374 s (fast-spin theory 2π I₁/L = 0.09375 s).
- Where mgd/L fails: 1.5 turns/s at 30 cm, dip 40.1°, average rate 2.69 rad/s against 3.47. The page marks
  the formula "only rough" when the dip exceeds 10°.

### Limitations
- The held end of the axle is fixed; a real string lets it move. No friction or air drag, so the spin never
  drops and the bobbing never dies out (a real wheel's usually does, quickly).
- Rigid bodies and point balls; the spinning-disc spokes are drawn slower than the true spin.
