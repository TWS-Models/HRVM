# HRVM

This weather model models the small scale vortexes that occur in the Perris-Elsinore convergence zone.

Initialized from NOAA RAP and nested down to a 150 m large-eddy grid over Perris and Romoland (33.7355 to 33.8045 N, 117.2265 to 117.1254 W). Grids: 4050 m, 1350 m, 450 m, 150 m. Forecast maps and data come from the 150 m grid. One run a day, 18Z + 6 h.

**This does not resolve individual dust devils**, which are mostly 10-100 m wide. At 150 m the model can show the larger convective circulations and convergence lines where they are favoured. Terrain and land use come from roughly 1 km data.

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
