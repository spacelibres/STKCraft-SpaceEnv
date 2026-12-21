# Viewer interface styles

The stylesheet uses the spacelibre electric-orbit palette: blue primary, red secondary, yellow accent, pure-black backgrounds, Arial typography and responsive controls.

This directory contains shared interface styles, not a standalone website. The local viewer uses separately supplied environment data. Generated HTML, datasets, test tools, screenshots and machine-specific information are excluded from this distribution.

The project retains its original Albatross mark and attribution in the assets directory. Scientific color legends retain their physical meaning; illumination colors do not represent measured temperature.

## Scientific density interpretation

The local density view uses MASTER spatial number density in km^-3, cumulative over the selected diameter bins. Its logarithmic color scale shows numerical limits and is shared across regions for a fixed size selection. Changing the size selection rescales the range. Zero-density cells are excluded from the positive logarithmic range.

Display points sample an azimuth-averaged density grid; they are not individual tracked objects. Additive transparency and viewing geometry affect apparent brightness, so overlapping brightness must not be read as an exact density value. Spatial density alone is not a collision probability; encounter assessment also requires relative motion, collision cross section and exposure time.
## Scientific scene presentation

The scientific scene uses **opaque pure black (`#000000`)** for its canvas,
page, stage and panels. Decorative gradient, star and noise backgrounds are
not part of this presentation. Particle, field and quantity colors keep
their scientific meanings; the approved logo remains unchanged.

Keep the main view concise: short title, essential controls, UTC, numerical
readouts and quantitative legends. Explanatory prose, source identity and
model limitations belong in collapsed source details. This presentation
change does not change model equations, sampling, spatial scale or units.
