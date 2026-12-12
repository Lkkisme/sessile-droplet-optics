# Sessile Water Droplet on an OLED Microcavity Display — 3D Ray-Traced Optics

**Kangkai Liang** · experimental optical physics interactive notebook

A water droplet resting on a white OLED screen looks dark on the side nearest the viewer, shows a bright band of
magnified red, green and blue subpixels along its far crescent, and has a shiny rim. This notebook reproduces
all three effects from first principles in a real-time 3D viewport, and lets you switch the cause off.

## Run it

- **Viewer** — open `index.html` (double-click from disk, or serve the folder over HTTPS). There is nothing to
  install or build: one HTML file, one classic script, no external requests. WebGL2 is required.
- **Headless Node API** — the same `optics_sim.js` runs directly under Node.js (`const DropletOptics = require("./optics_sim.js")`)
  and exports the transfer-matrix microcavity solver, Cauchy dispersion, Maxwell Fresnel equations, and CPU 3D ray tracer.

| File | Role |
| --- | --- |
| `index.html` | Layout, styling and control markup |
| `optics_sim.js` | Physics, CPU ray tracer, WebGL2 shaders and viewport logic |

## The physics in one paragraph

Every flat interface of the display stack conserves the in-plane wave-vector **q = n·sinθ**. A ray that leaves
the dry screen into air can never carry q > 1, which inside the cover glass is the 41.5° limit. Water
(n ≈ 1.335) lifts that limit to q ≈ 1.335, so through the near side of the droplet the camera looks into the
panel at angles that are otherwise invisible. A top-emitting microcavity is tuned for q = 0; its radiance
falls steeply with q, and that near zone turns dark. On the far side the curved surface bends the view back
toward the panel normal (q < 0.65), where the cavity is bright and the droplet magnifies the subpixel matrix.
At the silhouette the incidence is grazing, Fresnel reflectance approaches 1, and the rim mirrors the
surrounding screen and the room lights.

## Model

- **Dispersion** — Cauchy fits, n_w(λ) = 1.3240 + 0.00314/λ² and n_g(λ) = 1.5040 + 0.00420/λ² (λ in µm), traced
  separately at 622, 532 and 460 nm, which produces the colour fringes.
- **Fresnel** — exact unpolarised Maxwell coefficients with total internal reflection.
- **Microcavity** — 2×2 complex transfer matrices for Ag anode / organic (n = 1.78) / 20.5 nm Mg:Ag cathode /
  65 nm capping layer (n = 1.95) / glass (n = 1.51). Horizontal-dipole emission, TE and TM averaged, integrated
  over each Gaussian emission line, tabulated on 33 nodes of q ∈ [0, 1.35] and normalised at q = 0.
- **Pixel wells** — exact 2D circular-well geometric overlap for subpixels recessed by the pixel-definition layer (PDL) of depth h_PDL.
- **Geometry** — spherical cap of contact radius 2 mm and contact angle θ_c on a 3D 26 × 26 mm OLED display module coupon; emitters
  lie h_g below the glass surface; up to three internal bounces inside the droplet.
- **Subpixels** — a Diamond-PenTile cell (red and blue diamonds, two green ovals) whose mask is divided by its
  fill fraction, so resolved subpixels and the unresolved white screen carry the same mean radiance.
- **Rendering** — a fullscreen-triangle fragment shader traces each pixel analytically. Subpixel
  anti-aliasing uses a ray-differential footprint traced through the refraction, with no screen-space
  derivatives. Frames are drawn on demand only, so an idle page uses no GPU time.

## Controls

| Input | Action |
| --- | --- |
| Drag / one finger | Turntable orbit with inertia |
| Right-drag, Shift-drag / two fingers | Pan |
| Wheel / pinch | Exponential zoom, down to single subpixels |
| Hover / tap | Ray probe: q, θ_glass, Fresnel R and L_cavity(q) of that exact ray |
| Axis gizmo | Click X, Y or Z to snap the view |

The **falsification switch** replaces the cavity with an ideal Lambertian emitter. The dark zone disappears
while the geometry stays identical, which isolates microcavity angular detuning as its cause. The mini plot
shows the live L(q) table that the shader samples, the q = 1 barrier and the q of the probed ray.

## Modelling choices worth knowing

- **Exposure** follows the camera's polar angle so that the flat dry screen always renders at about 72 % sRGB,
  as a phone camera's auto-exposure would. Brightness is therefore relative to the dry screen in each view.
- **Virtual lens** — the blend from resolved subpixels to uniform white uses a macro lens blur spot of 1/165 of the short
  frame side. At the default framing the dry screen shows subtle micro-weave and the far crescent resolves RGB subpixels; zooming in
  resolves individual subpixel apertures.
- **PDL shadowing length** defaults to 0.115 × cell pitch (the recessed subpixel emissive opening width).
- **Overlay rays** can be toggled on via `3D Ray Paths` (traced along the 62° reference meridian with live traced values), while hovering or tapping anywhere probes that exact ray in 3D.
- Secondary rays that leave the droplet see the dry screen without the droplet in the way, and the stage
  outside the coupon is a flat dark surface.
