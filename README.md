# Science Lab

Interactive physics, chemistry, biology, maths and computing experiments that run in the browser.
Part of [Science Front](https://science-front.github.io/). Live at https://science-front.github.io/science-lab/

## Demos

| Demo | Subject | Folder |
|---|---|---|
| Double-slit experiment | Physics | `docs/demos/double-slit/` |
| Gravitational lensing | Physics | `docs/demos/gravitational-lensing/` |
| Quantum eraser | Physics | `docs/demos/quantum-eraser/` |
| Black hole up close | Physics | `docs/demos/black-hole/` |
| Radioactive dating: nature's clocks | Physics | `docs/demos/radioactive-dating/` |
| Doppler effect: why a passing siren drops in pitch | Physics | `docs/demos/doppler/` |
| Wave interference: when two waves make silence | Physics | `docs/demos/wave-interference/` |
| 3D arrows: why a spinning wheel turns instead of falling | Physics | `docs/demos/cross-product/` |
| Centre of mass: the point that keeps it simple | Physics | `docs/demos/centre-of-mass/` |
| Balance: why the door handle is far from the hinge | Physics | `docs/demos/balance/` |
| Spin: why pulling your arms in speeds you up | Physics | `docs/demos/spin/` |
| Seasons and eclipses: the tilted Earth | Astronomy | `docs/demos/seasons-eclipses/` |
| Hydrogen atom | Chemistry | `docs/demos/hydrogen-atom/` |
| Chemical equilibrium: reactions that never stop | Chemistry | `docs/demos/chemical-equilibrium/` |
| Common ancestry and the tree of life | Biology | `docs/demos/tree-of-life/` |
| Natural selection and drift | Biology | `docs/demos/natural-selection/` |
| Everyone's common ancestor | Biology | `docs/demos/common-ancestor/` |
| Epidemics: how outbreaks grow and stop | Biology | `docs/demos/epidemics/` |
| Population growth: doubling, limits and cycles | Biology | `docs/demos/population-growth/` |
| Genes in a pea pod: dominant and recessive | Biology | `docs/demos/pea-genetics/` |
| Fourier epicycles | Maths | `docs/demos/fourier-epicycles/` |
| Galton board | Maths | `docs/demos/galton-board/` |
| Chaos: the double pendulum | Maths | `docs/demos/chaos/` |
| Trig ratios: the angle decides everything | Maths | `docs/demos/trig-ratios/` |
| Heights and distances: measure what you can't reach | Maths | `docs/demos/heights-distances/` |
| Trig identities: Pythagoras in disguise | Maths | `docs/demos/trig-identities/` |
| Algorithm race: sorting and pathfinding | Computing | `docs/demos/algorithm-race/` |

## Layout

```
docs/                    everything that gets published (GitHub Pages serves this folder)
  index.html             home page: the catalogue of demos
  demos.js               the catalogue list (title, subject, summary) and chapter guides
  chapters/<slug>/       a chapter guide: its demos in reading order
  shared/lab.css         shared colours, fonts and controls (light and dark mode)
  demos/<slug>/index.html  one self-contained page per demo
```

Pages are plain HTML, CSS and JavaScript with no build step and no external
libraries, so they work offline and from `file://`.

How each demo is computed (models, numerical methods, accuracy settings, the checks
that were run, and pitfalls already fixed) is in [METHODS.md](METHODS.md). Read the
demo's section there before changing its maths.

## Publish

GitHub Pages publishes the `docs/` folder of the `main` branch
(repo Settings → Pages → Deploy from a branch → `main` / `/docs`).
Pushing to `main` is publishing: the site updates a minute or two later.

The old address, `kalpaka-studio.github.io/science-lab/`, only holds redirect pages
that forward to the new address (keeping the rest of the link, so old share links work).

## Fourier drawing files

The Fourier epicycles demo can save a drawing as `fourier-drawing.json` or as a share
link (`.../fourier-epicycles/#d=...`). Both hold only the circles:

```json
{
  "type": "science-lab-fourier-drawing", "version": 1,
  "circlesInUse": 80,
  "visible": [[0, 0.28], [0.457, 0.66]],
  "circles": [[1, 120.5, -33.2], [-1, 40.1, 12.7]]
}
```

Each circle is `[k, x, y]`: it turns `k` times per loop and its arm starts at `(x, y)` pixels,
so the picture is the sum of `(x + iy)·e^(2πikt)` for t from 0 to 1. `visible` lists the parts
of the loop that are real strokes; the rest is drawn see-through. Links use a compact 16-bit
binary form of the same data (version 2 in `pack()` / `unpack()`). Files saved before the
move to Science Front say `"kalpaka-fourier-drawing"` and still open.

## Add a new demo

1. Create `docs/demos/<slug>/index.html`. Copying the double-slit page is the
   quickest start: keep the `<link rel="stylesheet" href="../../shared/lab.css">`
   line and the breadcrumb back to `../../`.
2. Add an entry to `docs/demos.js` with the same `slug`, a title, subject
   (Physics, Chemistry, Maths, ...) and a one-line summary. Subject filter
   buttons appear on the home page once there are two or more subjects.
3. Add a row to the table above.
4. Open `docs/index.html` in a browser to check it, then commit and push.
