# HRVM

This weather model models the small scale vortexes that occur in the Perris-Elsinore convergence zone.

Initialized from NOAA RAP and nested down to a 150 m large-eddy grid over Perris and Romoland (33.7355 to 33.8045 N, 117.2265 to 117.1254 W). Grids: 4050 m, 1350 m, 450 m, 150 m. Forecast maps and data come from the 150 m grid. One run a day, 18Z + 6 h.

**This does not resolve individual dust devils**, which are mostly 10-100 m wide. At 150 m the model can show the larger convective circulations and convergence lines where they are favoured. Terrain and land use come from roughly 1 km data.

## Map products

Dust Devil Chance, max updraft, rotation (near-surface vorticity, 0-3 km updraft helicity), 10 m wind and gusts, 2 m temperature, dew point and humidity, CAPE and composite reflectivity.

**Dust Devil Chance** is a 0-100 index, not a probability, and has not been checked against sightings. It is high when hot ground sits under a deep mixed layer (convective velocity 0.8 to 2.8 m/s, ground 4 to 18 K warmer than 2 m air) and fades out as 10 m wind goes from 5 to 11 m/s. It is zero over water and in rain.

## Red-box test (50 m)

Run **Actions → wrf-forecast → Run workflow** and tick `red_box_test`. It adds a 50 m grid over the area north of Ellis Avenue and runs 1 hour. Blank cycle picks the newest; one from late morning (19-20Z) suits dust devils. Its results replace the latest HRVM run.

## Data assimilation

HRVM currently runs WRFDA radar assimilation for NEXRAD Level II radial velocity. Reflectivity is not assimilated: WRFDA cannot do it with the generic `cv_options = 3` background error. Experimental conventional surface-observation assimilation is also wired into that same WRFDA analysis:

- ASOS/METAR reports are retrieved from the Iowa Environmental Mesonet for California, Arizona, and Nevada.
- Reports are time- and location-filtered, checked for plausible values, and converted to WRFDA LITTLE_R.
- WRFDA OBSPROC converts LITTLE_R into `ob.ascii`, which is supplied alongside the existing radar observations.
- The feature is **off by default**. Scheduled forecasts continue using the existing radar-only analysis.

### Test METAR preprocessing

1. Run **Actions → metar-assimilation-smoke-test → Run workflow** with a UTC cycle (`YYYYMMDDHH`).
2. Confirm that the workflow creates both `obs.little_r` and `ob.ascii` and inspect the uploaded diagnostics.
3. For a manual forecast experiment, run **Actions → wrf-forecast** and enable `enable_metar_assimilation`. Leave it off if the smoke test fails.

The manual forecast option is experimental; verify the WRFDA observation counts and analysis impact before using it routinely. It does not change the scheduled forecast behavior.

## Rebuilding the static geographic fields

Run the **make-geo** workflow before the first forecast, and again after changing the grid layout. It commits `static/geo_em.d01.nc` to `d05.nc` and a preview of the 150 m domain.

If any calculations are incorrect, or things need to be fixed, please open an issue.
