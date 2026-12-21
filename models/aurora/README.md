# NOAA OVATION geographic forecast grid

`read_ovation(text)` reads the NOAA SWPC distributed OVATION JSON using only
the Python standard library. `nearest(grid, latitude_deg, longitude_deg)`
returns a source-node probability estimate and status. No data is downloaded
automatically, and no downloaded product is included in this publication.

```python
from models.aurora import read_ovation, nearest

with open("ovation_snapshot.json", encoding="utf-8") as source:
    grid = read_ovation(source.read())
value = nearest(grid, 65.0, -147.0)
```

## Quantities and coordinates

The custom `MultiPoint` wire format declares `[Longitude, Latitude, Aurora]`.
Its third coordinate is the provider's aurora probability estimate on a
0..100 percent scale, **not an altitude**. Geographic longitude is east-positive.
The adapter preserves both UTC timestamps: upstream observation time and
forecast time. It does not assume a fixed 30-minute lead or add another
propagation delay. The payload does not identify a complete executable model
revision or prove whether solar wind or fallback Kp supplied the forcing.

A complete 360 by 181 one-degree source-node grid is required. Explicit
longitude labels are used, including normalization of negative longitudes;
no 180-degree shift is inferred from array position. Output is latitude-major,
south to north, with longitudes 0..359. Invalid coordinates, duplicates,
incomplete grids, non-finite/out-of-range estimates and reversed UTC order
are rejected. Explicit null is preserved as missing; zero is a valid zero.

`nearest` wraps longitude. Half-degree ties choose the node north/east of the
query. It does not smooth, interpolate, regrid, rescale to the current maximum
or re-run the magnetic-to-geographic transformation. At a physical pole,
different longitude labels describe the same point. If the provider gives
different values along that endpoint row, a query selecting it returns
`ambiguous pole`, not an arbitrary value or an invented average.

## Interpretation limits

This is an adapter for a published empirical-model forecast. It is not a
reimplementation or independent validation of OVATION, a satellite image,
measured radiance, energy flux, a weather-adjusted local viewing probability,
an emission spectrum/altitude profile or a particle-trajectory calculation.
Daylight, cloud, terrain and ground visibility are not evaluated. Forecast
data do not become simultaneous with a separately loaded historical magnetic
or radiation model merely by displaying them together.

A downstream spherical overlay is a map projection. Any small radial offset
to avoid rendering overlap must not be labeled as auroral emission altitude.
An application must not extrude this two-dimensional probability product
into inferred physical curtains or infer particle tracks from it.

## Provenance

- [NOAA forecast product and model description](https://www.swpc.noaa.gov/products/aurora-30-minute-forecast)
- [NOAA geographic JSON endpoint](https://services.swpc.noaa.gov/json/ovation_aurora_latest.json)
- [NASA CCMC model description](https://ccmc.gsfc.nasa.gov/models/Ovation-Prime~2.3/)

The archived NOAA plotting source recorded in `PROVENANCE.json` supports
interpretation of the distributed geographic probability product. It is a
historical reference, not proof of the current operational pipeline's exact
revision. No upstream numerical source is copied or executed by this adapter.
Local verification covers explicit coordinate identity, longitude seam,
midnight crossing, missing/zero distinction, malformed records and ambiguous
polar rows; it does not establish forecast skill.
