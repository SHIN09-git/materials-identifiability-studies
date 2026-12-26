# Materials Microstructure & Multiphysics Identifiability Studies

[中文版 / Chinese](README.zh.md) · [Profile Index](https://github.com/SHIN09-git) · [Machine-Readable Catalog (`index/studies.json`)](index/studies.json)

This repository is the **L2 research hub** for `SHIN09-git`, organizing focused studies on microstructure characterization, transport bounds, electrochemistry, mechanics, and thermal/phonon inverse identifiability on `main` under `studies/`.

<!-- AUTO-SUMMARY:START -->
> Indexed studies: **755** (initial migrated lineage: **755** studies across **94** source branches) · Python **751** · C++ **1** · Lean 4 **1**
<!-- AUTO-SUMMARY:END -->

> **Lossless Archive & Provenance (2026-12-24)**: The initial 755 study directories migrated from 94 source `research/*` branches were copied **byte-for-byte** under a flat `studies/<slug>/` layout so all 493 cross-study relative links (`../<sibling>/README.md`) remain intact without modifying any source branch or checksum. Original repositories, branches, introducing commit SHAs, and Git tree SHAs are recorded in [`data/provenance.json`](data/provenance.json); the live index is in [`index/studies.json`](index/studies.json). These are open research notes and verification scripts, not peer-reviewed journal articles.

---

## 1. Browse by Subfield

<!-- AUTO-SUBFIELDS:START -->
| Subfield | Studies | Scope | Index |
| :--- | :---: | :--- | :--- |
| **Diffusion, Grain Boundaries, Arrhenius & Microstructure Inverse** | **307** | Diffusion, grain boundaries, Arrhenius kinetics, CT interfaces, texture/Winterbottom & depth inversion | [`index/diffusion-microstructure-inverse.md`](index/diffusion-microstructure-inverse.md) |
| **Mechanics, Metamaterials, Fracture & Indentation** | **147** | Auxetics, pentamodes, elastic-conductivity tradeoffs, fracture/cracks, indentation, flexoelectricity & viscoelasticity | [`index/mechanics-metamaterials-fracture.md`](index/mechanics-metamaterials-fracture.md) |
| **Electrochemistry, Batteries, Impedance & Separators** | **105** | MIEC impedance, PITT/DVA, cycling pressure, separators, electrolytes, microkinetics & DRT bands | [`index/electrochemistry-batteries.md`](index/electrochemistry-batteries.md) |
| **Porous Media, Stokes Permeability, TPMS & Knudsen Transport** | **98** | Periodic Stokes permeability, Gyroid/Schwarz TPMS, scaffolds, Brinkman & Knudsen transport | [`index/porous-stokes-knudsen.md`](index/porous-stokes-knudsen.md) |
| **Thermal Transport, Phonon MFP, Thermoelectrics & Spectral Inverse** | **98** | Thermal waves/phase, phonon MFP, thermoelectric Seebeck reversal, thermal desorption & Matsubara continuation | [`index/thermal-phonon-thermoelectric.md`](index/thermal-phonon-thermoelectric.md) |
<!-- AUTO-SUBFIELDS:END -->

- **Original Research Branch Lineage (94 source branches: 62 leaf lines + 32 ancestor milestones)**: [`index/research-lines.md`](index/research-lines.md)
- **Full Machine-Readable Catalog**: [`index/studies.json`](index/studies.json)

---

## 2. Selected Starter Guides

<!-- AUTO-STARTERS:START -->
- **Diffusion, Grain Boundaries, Arrhenius & Microstructure Inverse** ([all 307 studies](index/diffusion-microstructure-inverse.md))
  - [`arrhenius-isotropic-high-contrast-sharp`](studies/arrhenius-isotropic-high-contrast-sharp/README.md): Establishes sharp high-contrast apparent Arrhenius activation-energy ambiguity for isotropic ceramics at a fixed conductivity anchor.
  - [`ct-thermal-step-unknown-interface-offset`](studies/ct-thermal-step-unknown-interface-offset/README.md): In an ideal perfectly conducting planar interface model with nonzero temperature jump, known normal, and known side assignment, measuring 4 points on one side and 2 on the other at one known time determines the normal interface position.
  - [`grain-boundary-junction-continuum-certificates`](studies/grain-boundary-junction-continuum-certificates/README.md): Provides certified continuum examples for the bulk-logarithmic triple-junction crossover in grain-boundary transport.
- **Mechanics, Metamaterials, Fracture & Indentation** ([all 147 studies](index/mechanics-metamaterials-fracture.md))
  - [`conductivity-matched-elastic-shear`](studies/conductivity-matched-elastic-shear/README.md): Shows that matching conductivity, solid volume fraction, and wall area still leaves 3D elastic shear modulus separated.
  - [`auxetic-six-spatial-readings`](studies/auxetic-six-spatial-readings/README.md): In a 3D homogeneous linear elastic medium, measuring Poisson's ratio along six prescribed orthogonal load/transverse direction pairs with every reading ≤ −1 + δ (for sufficiently small δ > 0) forces all directional Poisson's ratios close to −1.
  - [`auxetic-five-mixed-loads`](studies/auxetic-five-mixed-loads/README.md): Quantifies the sharp tradeoff when certifying 3D auxetic behavior from five mixed-stress loads (losing a square-root factor in error scaling).
- **Electrochemistry, Batteries, Impedance & Separators** ([all 105 studies](index/electrochemistry-batteries.md))
  - [`pitt-polydisperse-identifiability`](studies/pitt-polydisperse-identifiability/README.md): Identifies what parameters a spherical PITT transient determines when particle sizes vary.
  - [`pitt-published-graphite-size-replay`](studies/pitt-published-graphite-size-replay/README.md): Substitutes a published graphite particle-size distribution into an ideal spherical diffusion PITT model; fitting that simulated curve with a single particle size gives an early-time diffusivity estimate ~11.81× the long-time tail estimate.
  - [`drt-band-identifiability`](studies/drt-band-identifiability/README.md): With known total polarization resistance and a nonnegative relaxation spectrum, bounds how tightly finite-frequency impedance measurements constrain the polarization-resistance share below a relaxation-time threshold.
- **Porous Media, Stokes Permeability, TPMS & Knudsen Transport** ([all 98 studies](index/porous-stokes-knudsen.md))
  - [`gyroid-exact-stokes-void`](studies/gyroid-exact-stokes-void/README.md): Derives a certified exact-geometry Stokes permeability upper bound for the Schoen Gyroid.
  - [`knudsen-matched-chord`](studies/knudsen-matched-chord/README.md): Constructs connected cubic porous counterexamples showing matched volume fraction and mean chord do not determine Knudsen transport.
  - [`schwarz-exact-formation`](studies/schwarz-exact-formation/README.md): Certifies that the effective conductivity of exact Schwarz P and D surfaces lies strictly below the symmetric one-pole approximation.
- **Thermal Transport, Phonon MFP, Thermoelectrics & Spectral Inverse** ([all 98 studies](index/thermal-phonon-thermoelectric.md))
  - [`phonon-mfp-accumulation-rates`](studies/phonon-mfp-accumulation-rates/README.md): Derives a sharp noise rate law for recovering the phonon mean-free-path accumulation curve under a density prior.
  - [`isotropic-seebeck-reversal`](studies/isotropic-seebeck-reversal/README.md): Proves isotropic longitudinal Seebeck sign reversal in 2D and 3D composites with the optimal exponential contrast scale.
  - [`cattaneo-volume-phase-only-test`](studies/cattaneo-volume-phase-only-test/README.md): Shows three phase-only readings detect Cattaneo thermal memory in a matched volume eigenmode.
<!-- AUTO-STARTERS:END -->

---

## 3. Adding Studies & Graduating to Standalone Repositories

1. **Add an L2 study**: Place a new directory under `studies/<new-slug>/` with its own `README.md` and verification script (optionally adding `STUDY.yml` for custom `subfield`, titles, or `promoted: true`), then run:
   ```bash
   python3 scripts/rebuild_index.py
   python3 -m unittest discover -s tests -v
   ```
   After pushing to `main`, the profile workflow in [SHIN09-git/SHIN09-git](https://github.com/SHIN09-git/SHIN09-git) automatically picks up the updated counts and metadata.
2. **Graduate to an L1 standalone repository**: If a study grows into a full standalone preprint or audit intended for independent citation/DOI, extract it into its own repository with a `v1.0.0` release.
3. **Upstream Flagship Repositories**:
   - [microstructure-transport-limits](https://github.com/SHIN09-git/microstructure-transport-limits) — 3D 256³ 24-voxel continuum conductivity counterexample & sparse-probe certificates (source of the initial 753 migrated studies)
   - [pem-load-transfer-audit](https://github.com/SHIN09-git/pem-load-transfer-audit) — PEM water electrolysis cross-load audit (source of the initial 2 DRT studies)

## License

This release uses the [SHIN09 Research License 1.0](LICENSE). Eligible independent users can use Claude for research and publish their own evaluations of Claude. Anthropic and those acting for it may not use covered material to train or evaluate AI models or systems. See the [Base Terms](MITNC-1.1.txt) and [scope and exceptions](LICENSING.md).
