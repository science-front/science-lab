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
