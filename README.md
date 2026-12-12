# Sessile Droplet on an OLED Panel

Kangkai Liang

Viewed at a steep off-axis angle, a water droplet resting on a white OLED panel looks dark across its near side, resolves a bright band of magnified red, green, and blue subpixels along its far crescent, and shows a bright specular rim.

Open `index.html` in any WebGL2 browser (local file or static HTTPS). There are no external scripts or build steps.

## Mechanism

Every planar interface in the display stack conserves the in-plane wave-vector `q = n * sin(theta)`. Rays escaping a dry cover glass into air are restricted to `q <= 1`, which corresponds to `theta_glass <= 41.2 deg` at 532 nm (`n_g = 1.519`).

At a steep viewing angle (roughly `theta_view > 50 deg`), the curved near meniscus of an `84 deg` water droplet (`n_w = 1.335`) refracts camera rays into `q = 1.10 to 1.31` (`theta_glass = 46 to 60 deg`), opening an immersion window past the dry-air total-internal-reflection limit. Because a top-emitting OLED microcavity detunes rapidly at large `q` and recessed pixel-definition-layer (PDL) banks vignette oblique rays, the near region appears much darker than the surrounding dry screen. Near normal viewing (`0 deg`), refraction through the same cap stays below `q = 0.79`, so the dark immersion band vanishes.

On the far crescent, the opposite surface slope bends oblique camera rays back toward the panel normal (`q < 0.65`), where cavity radiance is high and refractive magnification resolves the subpixel lattice. Along the droplet silhouette, grazing incidence drives unpolarized Fresnel reflectance toward unity.

## Optical Model

* **Dispersion**: Cauchy fits `n_w(lambda) = 1.3240 + 0.00314 / lambda^2` and `n_g(lambda) = 1.5040 + 0.00420 / lambda^2` (`lambda` in um), traced at 622, 532, and 460 nm.
* **Stack cavity**: 2x2 complex transfer-matrix calculation for `Ag / organic (n = 1.78) / 20.5 nm Mg:Ag / 65 nm capping layer (n = 1.95) / glass (n = 1.519)`, TE/TM horizontal-dipole average integrated across each Gaussian emission band, tabulated over 33 nodes in `q in [0, 1.35]` and normalized at `q = 0`.
* **PDL bank vignetting**: circular-aperture geometric overlap approximation over depth `h_PDL` and effective well width `0.115 * cell_pitch`.
* **Subpixel lattice**: Diamond-PenTile unit cell normalized by channel fill fraction and filtered with an analytic ray-differential footprint (no screen-space derivatives), preserving mean white radiance between resolved and unresolved regions.
* **Scope note**: Switching `Microcavity` to `Lambertian` tests the cavity's contribution within this stack while keeping PDL vignetting independently adjustable (`h_PDL = 0 to 3.5 um`). Commercial OLED modules also include a circular polarizer (or color-filter-on-encapsulation black matrix) whose off-axis retardance and absorption add further attenuation at high `q`.
* **Exposure**: By default, camera gain tracks the dry panel up to `62 deg` (~72% sRGB, matching smartphone auto-exposure) while reporting the true dry-panel angular ratio `dry L/L0` in the top readout. Unchecking `Auto-expose dry panel` locks gain to `0 deg` normal incidence.
