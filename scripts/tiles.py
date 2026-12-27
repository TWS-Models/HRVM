#!/usr/bin/env python3
"""wrfout -> transparent Web-Mercator PNG layers + layers.json.  tiles.py OUTDIR WRFOUT..."""
import json, os, re, shutil, sys, time, warnings
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.tri as mtri
from matplotlib.colors import ListedColormap
from netCDF4 import Dataset
import frame_data
import obs_frame0
warnings.filterwarnings("ignore")
G, RD, CP, LV, EPS = 9.81, 287.05, 1005.0, 2.5e6, 0.622

def es(t): return 611.2*np.exp(17.67*(t-273.15)/(t-29.65))
def qs(t, p): return EPS*es(t)/np.maximum(p-es(t), 1)
def dewpt(q, p):
    x = np.log(np.maximum(q*p/(EPS+q), 1)/611.2); return 243.5*x/(17.67-x)+273.15
def tlcl(t, td): return 1/(1/(td-56)+np.log(t/td)/800)+56
def thetae(t, p, q):
    tl = tlcl(t, np.minimum(dewpt(q, p), t))
    return t*(1e5/p)**.2854*np.exp(q*(1+.81*q)*(3376/tl-2.54))
def at(x, coord, val):
    """x where coord (nz,ny,nx; increasing upward) equals val."""
    k = np.clip((coord < val).sum(0), 1, len(coord)-1)[None]
    c0, c1, x0, x1 = (np.take_along_axis(a, i, 0)[0] for a, i in ((coord,k-1),(coord,k),(x,k-1),(x,k)))
    return x0+(x1-x0)*np.clip((val-c0)/(c1-c0), 0, 1)

def parcel(T, p, q, z, t0, p0, q0):
    """CAPE, CIN, 0-3 km CAPE, parcel T at 500 hPa, LCL height (m AGL)."""
    tl = tlcl(t0, np.minimum(dewpt(q0, p0), t0)); pl = p0*(tl/t0)**(CP/RD)
    t, pp, tp = tl.copy(), pl.copy(), np.empty_like(T)
    for k in range(len(p)):
        dry = p[k] >= pl
        end = np.where(dry, pl, p[k]); dp = (end-pp)/4
        for _ in range(4):
            r = qs(t, pp)
            t = t+dp*(RD*t+LV*r)/(pp*(CP+LV*LV*r*EPS/(RD*t*t)))
            pp = pp+dp
        tp[k] = np.where(dry, t0*(p[k]/p0)**(RD/CP), t)
    qp = np.where(p >= pl, q0, qs(tp, p))
    tve = T*(1+.61*q)
    b = G*(tp*(1+.61*qp)-tve)/tve
    b = np.where(p <= p0, b, 0)
    dz = np.gradient(z, axis=0)
    cape = (np.maximum(b, 0)*dz).sum(0)
    top = np.where(b > 0, z, -1).max(0)
    cin = np.where(cape > 0, (np.minimum(b, 0)*dz*(z < top)).sum(0), 0)
    low = (np.maximum(b, 0)*dz*(z <= 3000)).sum(0)
    return cape, cin, low, at(tp, -p, -5e4), np.maximum(at(z, -p, -pl), 0)

def dust_devil(thv, z, hfx, tsk, t2, ps, wind):
    """Dust devil chance, 0-100. An untuned index, not a calibrated probability.
    Needs hot ground under a deep well-mixed layer (convective velocity w*) and
    winds light enough not to tear the vortices apart."""
    ramp = lambda x, lo, hi: np.clip((x-lo)/(hi-lo), 0, 1)
    # boundary layer top: first level 0.5 K warmer (virtual potential) than the lowest.
    # Worked out here because the large-eddy grids run without a PBL scheme.
    top = thv > thv[0]+.5
    zi = np.where(top.any(0), np.take_along_axis(z, top.argmax(0)[None], 0)[0], z[-1])
    wstar = np.cbrt(G/thv[0]*np.maximum(hfx, 0)/(ps/(RD*t2)*CP)*zi)
    heat = np.sqrt(ramp(wstar, .8, 2.8)*ramp(tsk-t2, 4, 18))
    return 100*heat*(1-ramp(wind, 5, 11)), zi

def fields(ds):
    g = lambda n: np.ma.filled(ds[n][0], np.nan).astype(float)
    p = g("P")+g("PB"); zs = (g("PH")+g("PHB"))/G
    z = (zs[1:]+zs[:-1])/2-g("HGT")
    T = (g("T")+300)*(p/1e5)**(RD/CP); q = np.maximum(g("QVAPOR"), 1e-8)
    u, v = g("U"), g("V"); u = (u[..., 1:]+u[..., :-1])/2; v = (v[:, 1:]+v[:, :-1])/2
    s, c = g("SINALPHA"), g("COSALPHA"); u, v = u*c-v*s, v*c+u*s
    u10, v10 = g("U10"), g("V10"); u10, v10 = u10*c-v10*s, v10*c+u10*s
    t2, q2, ps = g("T2"), g("Q2"), g("PSFC"); w10 = np.hypot(u10, v10)
    F, out = lambda k: (k-273.15)*9/5+32, {}
    def add(name, val, lo, hi, cmap="turbo", hide=None):
        out[name] = (val, lo, hi, cmap, hide)
    r = g("REFL_10CM")

    thv = T*(1e5/p)**(RD/CP)*(1+.61*q)
    chance, zi = dust_devil(thv, z, g("HFX"), g("TSK"), t2, ps, w10)
    chance = np.where(r[0] > 30, 0, chance)  # none in rain
    if "LANDMASK" in ds.variables:
        chance = np.where(g("LANDMASK") > .5, chance, 0)
    add("Dust Devil Chance (index)", chance, 0, 100, "YlOrRd", 5)

    add("2m Temperature (F)", F(t2), 0, 110)
    add("2m Dew Point (F)", F(dewpt(q2, ps)), 0, 75, "BrBG")
    add("2m Relative Humidity (%)", np.clip(100*q2*ps/(EPS+q2)/es(t2), 0, 100), 0, 100, "BrBG")

    add("10m Wind (kt)", w10*1.944, 0, 40)
    spd = np.hypot(u, v); inpbl = z <= np.maximum(zi, z[0]+1)
    add("Wind Gust estimate (kt)", np.maximum(w10, np.where(inpbl, spd, 0).max(0))*1.944, 0, 50)
    if "WSPD10MAX" in ds.variables:
        add("10m Wind 1h Max (kt)", g("WSPD10MAX")*1.944, 0, 40)
    if "W_UP_MAX" in ds.variables:
        add("Max Updraft 1h (m/s)", g("W_UP_MAX"), 0, 10, hide=.5)

    add("Composite Reflectivity (dBZ)", r.max(0), 5, 75, hide=5)

    # rotation, either direction
    vort = np.gradient(v, ds.DX, axis=2)-np.gradient(u, ds.DY, axis=1)
    add("Near-Surface Rotation, 0-500m (1e-3/s)", np.where(z <= 500, np.abs(vort), 0).max(0)*1e3, 0, 40, "turbo", 3)
    w = g("W"); w = (w[1:]+w[:-1])/2
    add("0-3km Updraft Helicity, instant (m2/s2)", (np.maximum(w, 0)*vort*np.gradient(z, axis=0)*(z <= 3000)).sum(0), 0, 150, hide=5)
    if "UP_HELI_0_3KM_MAX" in ds.variables:
        add("0-3km Updraft Helicity 1h Max (m2/s2)", g("UP_HELI_0_3KM_MAX"), 0, 200, "turbo", 5)

    low = p >= ps-1e4; n = np.maximum(low.sum(0), 1)
    k = np.where(p >= ps-3e4, thetae(T, p, q), 0).argmax(0)[None]
    pick = lambda a: np.take_along_axis(a, k, 0)[0]
    parcels = {"Surface-Based": (t2, ps, q2),
               "Mixed-Layer": ((T*(1e5/p)**(RD/CP)*low).sum(0)/n*(ps/1e5)**(RD/CP), ps, (q*low).sum(0)/n),
               "Most-Unstable": (pick(T), pick(p), pick(q))}
    for name, start in parcels.items():
        cape, _, low3, _, _ = parcel(T, p, q, z, *start)
        add(f"{name} CAPE (J/kg)", cape, 0, 4000, hide=25)
        if name == "Surface-Based":
            add("0-3km CAPE (J/kg)", low3, 0, 300, hide=5)
    return out

# hour-0 layer -> the field observations can replace
OBSERVED = {"refl": "Composite Reflectivity (dBZ)", "temp": "2m Temperature (F)",
            "dewp": "2m Dew Point (F)", "wind": "10m Wind (kt)"}

def observe(ds, out):
    """Swap observed values into hour 0; returns the names of the layers changed."""
    cycle = re.sub(r"\D", "", getattr(ds, "START_DATE", ""))[:10]
    grid = [np.ma.filled(ds[n][0], np.nan).astype(float) for n in ("XLAT", "XLONG", "HGT")]
    here = os.path.dirname(os.path.abspath(__file__))
    new = obs_frame0.apply(os.path.join(here, "../obs0.npz"), cycle, *grid, {k: out[n][0] for k, n in OBSERVED.items()})
    for key, val in new.items():
        out[OBSERVED[key]] = (val, *out[OBSERVED[key]][1:])
    return [OBSERVED[k] for k in new]

def main(outdir, files):
    os.makedirs(outdir, exist_ok=True); files = sorted(files)
    with Dataset(files[0]) as ds:
        lat, lon = ds["XLAT"][0].filled(), ds["XLONG"][0].filled()
        cycle = getattr(ds, "START_DATE", "")
    merc = lambda a: np.degrees(np.log(np.tan(np.pi/4+np.radians(a)/2)))
    y = merc(lat); ny, nx = lat.shape
    i = np.arange(ny*nx).reshape(ny, nx)
    a, b, c, d = i[:-1, :-1], i[:-1, 1:], i[1:, 1:], i[1:, :-1]
    tri = mtri.Triangulation(lon.ravel(), y.ravel(), np.r_[np.c_[a.ravel(), b.ravel(), c.ravel()], np.c_[a.ravel(), c.ravel(), d.ravel()]])
    W = 690; H = int(W*np.ptp(y)/np.ptp(lon))
    gx, gy = np.meshgrid(np.linspace(lon.min(), lon.max(), W), np.linspace(y.max(), y.min(), H))
    index = f"{outdir}/layers.json"
    layers = json.load(open(index))["layers"] if os.path.exists(index) else {}
    observed = json.load(open(index)).get("observed", []) if os.path.exists(index) else []
    shutil.copy(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../web/map.html"), f"{outdir}/index.html")
    def save(name, val, lo, hi, cmap, hide, h):
        img = mtri.LinearTriInterpolator(tri, np.nan_to_num(val, nan=-9e9).ravel())(gx, gy).filled(-9e9)
        if isinstance(cmap, ListedColormap):  # categories: never blend between codes
            score = np.stack([mtri.LinearTriInterpolator(tri, (val == c).astype(float).ravel())(gx, gy).filled(0)
                              for c in range(cmap.N+1)])
            img = np.where(img > -1e8, score.argmax(0), -9e9)
        rgba = plt.get_cmap(cmap)(np.clip((img-lo)/(hi-lo), 0, 1))
        rgba[..., 3] = (img > -1e8) & (True if hide is None else img >= hide)
        L = layers.setdefault(name, {"id": re.sub(r"[^a-z0-9]+", "-", name.lower()).strip("-"), "lo": lo, "hi": hi, "hours": []})
        L["hours"] += [] if h in L["hours"] else [h]; plt.imsave(f"{outdir}/{L['id']}_{h}.png", rgba)
        frame_data.write(L["id"], name, h, valid, val, lat, lon, lo, hi)
    for h, f in enumerate(files):  # one wrfout file per forecast hour
        done = f"{outdir}/done_{h}"  # written last, so it marks a finished hour
        if os.path.exists(done):
            continue
        with Dataset(f) as ds:
            valid = b"".join(ds["Times"][0]).decode()
            out = fields(ds)
            if h == 0:
                observed = observe(ds, out)
        for name, spec in out.items():
            save(name, *spec, h)
        json.dump({"bounds": [[float(lat_) for lat_ in (lat.min(), lon.min())], [float(lat.max()), float(lon.max())]], "cycle": cycle, "version": int(time.time()), "observed": observed, "layers": layers},
                  open(index, "w"))
        open(done, "w").close()
    print(len(layers), "layers")

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
