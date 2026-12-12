# Sessile Droplet on an OLED Panel

Live demo: https://lkkisme.github.io/sessile-droplet-optics/

Viewed at a steep off-axis angle, a water droplet resting on a white OLED panel looks dark across its near side, resolves magnified RGB Diamond-PenTile subpixels along its far crescent, and shows a bright specular rim.

Water (`n ≈ 1.335`) lifts the dry cover-glass total-internal-reflection limit (`q = n·sinθ <= 1`, `41.2°` in glass), coupling oblique rays on the near side into `q > 1` where top-emitting microcavity radiance drops off and PDL banks vignette the pixel wells, while bending far-side rays back toward the panel normal (`q < 0.65`).

Single-page WebGL2 ray tracer (`index.html` + `optics_sim.js`, zero external dependencies).
