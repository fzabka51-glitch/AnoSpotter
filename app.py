  &quot;&quot;&quot;TerraScan privat v5 – weltweiter Satelliten-Anomalie-Scanner
Sentinel-2 + Copernicus DEM + ESA WorldCover (kostenlos, Microsoft Planetary Computer),
Ortssuche via OpenStreetMap Nominatim, Export XYZ/TXT/CSV/KML/GPX.&quot;&quot;&quot;
import datetime as dt, json, math, os, re, urllib.parse, urllib.request, warnings
import contourpy, folium, numpy as np, pandas as pd, plotly.graph_objects as go, streamlit as st
import planetary_computer as pc, pystac_client, rasterio
from folium.plugins import MousePosition
from matplotlib.colors import LinearSegmentedColormap
from rasterio.enums import Resampling
from rasterio.transform import from_bounds
from rasterio.vrt import WarpedVRT
from rasterio.warp import transform as rio_transform
from scipy import ndimage
from scipy.interpolate import griddata
from streamlit_folium import st_folium
os.environ.update(GDAL_DISABLE_READDIR_ON_OPEN=&quot;EMPTY_DIR&quot;,
GDAL_HTTP_MERGE_CONSECUTIVE_RANGES=&quot;YES&quot;)
st.set_page_config(page_title=&quot;TerraScan privat&quot;, page_icon=&quot;��️&quot;, layout=&quot;wide&quot;)
# ═════════════════════════════════════════════ Einstellungen (hier
anpassbar)
PRESETS = {
&quot;Schweiz – Augusta Raurica&quot;: dict(lat=47.5339, lon=7.7220, radius=400,
profile=&quot;Vegetationsmerkmale&quot;,
info=&quot;Kaiseraugst · 400 m · Vegetation&quot;),

&quot;England – Stonehenge&quot;: dict(lat=51.1789, lon=-1.8262, radius=500,
profile=&quot;Vegetationsmerkmale&quot;,
info=&quot;Wiltshire · 500 m · Vegetation&quot;),
&quot;Ägypten – Gizeh&quot;: dict(lat=29.9792, lon=31.1342, radius=800, profile=&quot;Mikrorelief&quot;,
info=&quot;Kairo · 800 m · Mikrorelief&quot;),
&quot;Peru – Nazca-Linien&quot;: dict(lat=-14.6920, lon=-75.1490, radius=600, profile=&quot;Mineralisch&quot;,
info=&quot;Nazca · 600 m · Mineralisch&quot;),
&quot;Türkei – Kappadokien&quot;: dict(lat=38.6435, lon=34.8285, radius=350, profile=&quot;Mischstruktur&quot;,
info=&quot;Nevşehir · 350 m · Mischstruktur&quot;),
}
PALETTES = {
&quot;Satellitenradar&quot;: [&quot;#00c853&quot;, &quot;#00b0ff&quot;, &quot;#1a237e&quot;, &quot;#0b0b0b&quot;, &quot;#b71c1c&quot;, &quot;#ff6d00&quot;,
&quot;#ffd54f&quot;, &quot;#fff8e1&quot;],
&quot;Yilmaz Spektrum&quot;: [&quot;#69f0ae&quot;, &quot;#40c4ff&quot;, &quot;#7c4dff&quot;, &quot;#e040fb&quot;, &quot;#ff4081&quot;, &quot;#ffd740&quot;],
&quot;Geologischer Hügel&quot;: [&quot;#424242&quot;, &quot;#8d6e63&quot;, &quot;#ff8f00&quot;, &quot;#c0ca33&quot;, &quot;#43a047&quot;, &quot;#1e88e5&quot;],
&quot;Surfer Classic&quot;: [&quot;#0d47a1&quot;, &quot;#2196f3&quot;, &quot;#00e5ff&quot;, &quot;#76ff03&quot;, &quot;#ffeb3b&quot;, &quot;#ff9800&quot;, &quot;#f44336&quot;,
&quot;#ff80ab&quot;],
&quot;Wärme&quot;: [&quot;#000004&quot;, &quot;#420a68&quot;, &quot;#932667&quot;, &quot;#dd513a&quot;, &quot;#fca50a&quot;, &quot;#fcffa4&quot;],
&quot;Topografisch&quot;: [&quot;#006064&quot;, &quot;#4db6ac&quot;, &quot;#f5f5dc&quot;, &quot;#d7b98e&quot;, &quot;#8d6e63&quot;, &quot;#ffffff&quot;],
&quot;Scientific (Viridis)&quot;: [&quot;#440154&quot;, &quot;#3b528b&quot;, &quot;#21918c&quot;, &quot;#5ec962&quot;, &quot;#fde725&quot;],
}
PROFILES = [&quot;Mischstruktur&quot;, &quot;Vegetationsmerkmale&quot;, &quot;Bodenfeuchte&quot;, &quot;Mineralisch&quot;,
&quot;Mikrorelief&quot;]
CRS_OPTS = [&quot;WGS84 (Lon/Lat)&quot;, &quot;LV95 (Schweiz, EPSG:2056)&quot;, &quot;UTM (automatisch)&quot;]
MASK_CLASSES = [50, 80] # ESA WorldCover: 50 = Siedlung/bebaut, 80 = Wasser
MASK_BUFFER_PX = 2 # Rand um Siedlung/Wasser (Pixel à ~10 m)
STAC = &quot;https://planetarycomputer.microsoft.com/api/stac/v1&quot;
NOMINATIM = &quot;https://nominatim.openstreetmap.org/search&quot;
BANDS = [&quot;B02&quot;, &quot;B03&quot;, &quot;B04&quot;, &quot;B08&quot;, &quot;B11&quot;, &quot;B12&quot;]
EPS = 1e-6
ESRI =
(&quot;https://server.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer/tile/{z}/{y}/{x}&quot;,
&quot;Tiles © Esri&quot;)
BASEMAPS = {
&quot;Hybrid&quot;: [ESRI, (&quot;https://server.arcgisonline.com/ArcGIS/rest/services/Reference/&quot;
&quot;World_Boundaries_and_Places/MapServer/tile/{z}/{y}/{x}&quot;, &quot;Esri Labels&quot;)],
&quot;Satellit&quot;: [ESRI],
&quot;Terrain&quot;: [(&quot;https://{s}.tile.opentopomap.org/{z}/{x}/{y}.png&quot;, &quot;© OpenTopoMap&quot;)],
&quot;Strasse&quot;: [(&quot;https://{s}.tile.openstreetmap.org/{z}/{x}/{y}.png&quot;, &quot;© OpenStreetMap&quot;)],
}
# ═════════════════════════════════════════════ Ortssuche &amp;
Koordinaten
def parse_coords(t):

&quot;&quot;&quot;&#39;38.6435, 34.8285&#39; oder 38°38&#39;36.6&quot;N 34°49&#39;42.6&quot;E -&gt; (lat, lon).&quot;&quot;&quot;
t = (t or &quot;&quot;).strip()
if &quot;°&quot; in t:
p = re.findall(r&quot;&quot;&quot;(\d+(?:[.,]\d+)?)\s*°\s*(?:(\d+(?:[.,]\d+)?)\s*[&#39;′]\s*)?&quot;&quot;&quot;
r&quot;&quot;&quot;(?:(\d+(?:[.,]\d+)?)\s*(?:&quot;|″|&#39;&#39;)\s*)?([NSEOW])?&quot;&quot;&quot;, t, re.I)
if len(p) &lt; 2:
return None
f = lambda s: float((s or &quot;0&quot;).replace(&quot;,&quot;, &quot;.&quot;))
lat, lon = [(f(d) + f(m) / 60 + f(s) / 3600) * (-1 if h.upper() in (&quot;S&quot;, &quot;W&quot;) else 1)
for d, m, s, h in p[:2]]
else:
if re.search(r&quot;[A-Za-zÄÖÜäöüß]&quot;, t):
return None
n = re.findall(r&quot;[-+]?\d+(?:\.\d+)?&quot;, t)
if len(n) &lt; 2:
return None
lat, lon = float(n[0]), float(n[1])
return (lat, lon) if -90 &lt;= lat &lt;= 90 and -180 &lt;= lon &lt;= 180 else None

@st.cache_data(show_spinner=False, ttl=86400, max_entries=200)
def geocode(query):
url = NOMINATIM + &quot;?&quot; + urllib.parse.urlencode(
{&quot;q&quot;: query, &quot;format&quot;: &quot;jsonv2&quot;, &quot;limit&quot;: 6, &quot;accept-language&quot;: &quot;de&quot;})
req = urllib.request.Request(url, headers={&quot;User-Agent&quot;: &quot;TerraScan-privat/1.0 (private
Streamlit-App)&quot;})
with urllib.request.urlopen(req, timeout=10) as r:
data = json.load(r)
hits = []
for d in data:
s, n, w, e = map(float, d.get(&quot;boundingbox&quot;, [0, 0, 0, 0]))
span = max(abs(n - s), abs(e - w), 1e-4)
zoom = int(np.clip(math.log2(360 / span) + 1, 3, 17))
hits.append((d[&quot;display_name&quot;], float(d[&quot;lat&quot;]), float(d[&quot;lon&quot;]), zoom))
return hits
# ═════════════════════════════════════════════ Daten laden
def read_window(href, bbox, n, rs=Resampling.bilinear):
with rasterio.open(href) as src:
nd = src.nodata if src.nodata is not None else 0
with WarpedVRT(src, crs=&quot;EPSG:4326&quot;, transform=from_bounds(*bbox, n, n), width=n,
height=n, resampling=rs, src_nodata=nd, nodata=nd) as v:
a = v.read(1).astype(&quot;float32&quot;)
a[a == nd] = np.nan

return a

def load_worldcover(cat, bbox, n):
&quot;&quot;&quot;ESA WorldCover (neueste Version) – None, falls nicht verfügbar.&quot;&quot;&quot;
try:
items = list(cat.search(collections=[&quot;esa-worldcover&quot;], bbox=bbox).items())
if not items:
return None
year = lambda it: str(it.properties.get(&quot;start_datetime&quot;) or it.datetime or &quot;&quot;)[:4]
newest = max(year(it) for it in items)
wc = np.full((n, n), np.nan, &quot;float32&quot;)
for it in items:
if year(it) == newest:
wc = np.where(np.isnan(wc), read_window(it.assets[&quot;map&quot;].href, bbox, n,
Resampling.nearest), wc)
return None if np.isnan(wc).all() else wc
except Exception:
return None

@st.cache_data(show_spinner=False, ttl=86400, max_entries=20)
def load_satellite(lat, lon, radius, start, end, max_cloud, n_scenes):
dlat = radius / 111_320
dlon = dlat / max(math.cos(math.radians(lat)), 0.01)
bbox = (lon - dlon, lat - dlat, lon + dlon, lat + dlat)
n = int(np.clip(round(radius / 5), 64, 1000))
cat = pystac_client.Client.open(STAC, modifier=pc.sign_inplace)
items = sorted(cat.search(collections=[&quot;sentinel-2-l2a&quot;], bbox=bbox, datetime=f&quot;{start}/{end}&quot;,
query={&quot;eo:cloud_cover&quot;: {&quot;lt&quot;: max_cloud}}, max_items=60).items(),
key=lambda i: i.properties.get(&quot;eo:cloud_cover&quot;, 100))[:n_scenes]
if not items:
raise ValueError(&quot;Keine Szenen gefunden – Zeitraum vergrössern oder Wolkenlimit
erhöhen &quot;
&quot;(Heatmap → Satellitendaten).&quot;)
stack, scenes = {b: [] for b in BANDS}, []
for it in items:
scl = read_window(it.assets[&quot;SCL&quot;].href, bbox, n, Resampling.nearest)
bad = np.isin(np.nan_to_num(scl), [0, 1, 3, 8, 9, 10])
try:
off = 1000 if float(it.properties.get(&quot;s2:processing_baseline&quot;, 0)) &gt;= 4 else 0
except ValueError:
off = 0
for b in BANDS:

a = (read_window(it.assets[b].href, bbox, n) - off) / 10000
a[bad] = np.nan
stack[b].append(a)
scenes.append({&quot;Datum&quot;: str(it.datetime.date()), &quot;Wolken %&quot;:
round(it.properties[&quot;eo:cloud_cover&quot;], 1)})
with warnings.catch_warnings():
warnings.simplefilter(&quot;ignore&quot;)
bands = {b: np.nanmedian(np.stack(v), axis=0) for b, v in stack.items()}
if np.isnan(bands[&quot;B04&quot;]).all():
raise ValueError(&quot;Alle Pixel bewölkt – Zeitraum vergrössern oder Wolkenlimit erhöhen.&quot;)
dem = np.full((n, n), np.nan, &quot;float32&quot;)
for it in cat.search(collections=[&quot;cop-dem-glo-30&quot;], bbox=bbox).items():
dem = np.where(np.isnan(dem), read_window(it.assets[&quot;data&quot;].href, bbox, n), dem)
wc = load_worldcover(cat, bbox, n)
return bands, (None if np.isnan(dem).all() else dem), wc, scenes, bbox
# ═════════════════════════════════════════════ Analyse
def robust_z(x):
med = np.nanmedian(x)
mad = np.nanmedian(np.abs(x - med)) * 1.4826
return (x - med) / (mad if np.isfinite(mad) and mad &gt; EPS else np.nanstd(x) + EPS)

def anomaly(x, sigma):
m = np.isnan(x)
f = np.where(m, np.nanmedian(x), x)
hp = ndimage.gaussian_filter(f - ndimage.gaussian_filter(f, sigma), 0.8)
hp[m] = np.nan
return robust_z(hp)

def compute_index(b, dem, profile, pixel_m, feature_m):
s = max(feature_m / pixel_m, 1.5)
ndvi = (b[&quot;B08&quot;] - b[&quot;B04&quot;]) / (b[&quot;B08&quot;] + b[&quot;B04&quot;] + EPS)
ndmi = (b[&quot;B08&quot;] - b[&quot;B11&quot;]) / (b[&quot;B08&quot;] + b[&quot;B11&quot;] + EPS)
iron, clay = b[&quot;B04&quot;] / (b[&quot;B02&quot;] + EPS), b[&quot;B11&quot;] / (b[&quot;B12&quot;] + EPS)
with warnings.catch_warnings():
warnings.simplefilter(&quot;ignore&quot;)
if profile == &quot;Mischstruktur&quot;:
parts = [np.abs(anomaly(v, s)) for v in [ndvi, ndmi, iron, clay] + ([dem] if dem is not None
else [])]
z = robust_z(np.nanmean(np.stack(parts), axis=0))
elif profile == &quot;Vegetationsmerkmale&quot;:
z = -anomaly(ndvi, s)

elif profile == &quot;Bodenfeuchte&quot;:
z = anomaly(ndmi, s)
elif profile == &quot;Mineralisch&quot;:
z = robust_z(anomaly(iron, s) + anomaly(clay, s))
else:
if dem is None:
raise ValueError(&quot;Kein Höhenmodell für diese Region verfügbar – anderes Profil
wählen.&quot;)
z = np.abs(anomaly(dem, s))
return 50 + 25 * z # 100 ≙ 2σ Abweichung

def build_mask(wc):
m = np.isin(np.nan_to_num(wc), MASK_CLASSES)
return ndimage.binary_dilation(m, iterations=MASK_BUFFER_PX) if MASK_BUFFER_PX
and m.any() else m

def resample(a, res):
if a is None:
return None
m = np.isnan(a)
f = np.where(m, np.nanmedian(a) if (~m).any() else 0, a)
zf = (res / a.shape[0], res / a.shape[1])
out = ndimage.zoom(f, zf, order=1)[:res, :res]
if m.any():
out[ndimage.zoom(m.astype(&quot;float32&quot;), zf, order=0)[:res, :res] &gt; .5] = np.nan
return out.astype(&quot;float32&quot;)

def detect_objects(G, D, bbox, thr, min_px=3, max_n=40):
mask = np.nan_to_num(G, nan=-1e9) &gt;= thr
lab, n = ndimage.label(mask)
W, S, E, N = bbox
h, w = G.shape
px_m2 = ((E - W) * 111_320 * math.cos(math.radians((S + N) / 2)) / w) * ((N - S) * 111_320 /
h)
rows = []
if n:
ids = np.arange(1, n + 1)
for p, s, (r, c) in zip(ndimage.maximum(G, lab, ids), ndimage.sum(mask, lab, ids),
ndimage.maximum_position(G, lab, ids)):
if s &gt;= min_px:
la, lo = N - (r + .5) / h * (N - S), W + (c + .5) / w * (E - W)

hgt = float(D[r, c]) if D is not None and np.isfinite(D[r, c]) else np.nan
rows.append([round(la, 6), round(lo, 6), round(hgt, 1), round(float(p), 1),
round((p - 50) / 25, 2), int(s * px_m2),
f&quot;https://www.google.com/maps?q={la:.6f},{lo:.6f}&quot;])
df = pd.DataFrame(rows, columns=[&quot;Lat&quot;, &quot;Lon&quot;, &quot;Höhe m&quot;, &quot;Index&quot;, &quot;Stärke σ&quot;, &quot;Fläche m²&quot;,
&quot;Maps&quot;])
df = df.sort_values(&quot;Index&quot;, ascending=False).head(max_n).reset_index(drop=True)
df.insert(0, &quot;ID&quot;, [f&quot;A-{i:02d}&quot; for i in range(1, len(df) + 1)])
return df

def grid_points(df, n=250):
c = {k.lower().strip(): k for k in df.columns}
def col(*names):
for x in names:
if x in c:
return pd.to_numeric(df[c[x]], errors=&quot;coerce&quot;).to_numpy()
raise ValueError(f&quot;Spalte fehlt: {names[0]}&quot;)
lat, lon, val = col(&quot;lat&quot;, &quot;latitude&quot;, &quot;y&quot;), col(&quot;lon&quot;, &quot;lng&quot;, &quot;longitude&quot;, &quot;x&quot;), col(&quot;value&quot;, &quot;wert&quot;, &quot;z&quot;)
ok = np.isfinite(lat) &amp; np.isfinite(lon) &amp; np.isfinite(val)
lat, lon, val = lat[ok], lon[ok], val[ok]
if len(val) &lt; 4:
raise ValueError(&quot;Mindestens 4 gültige Punkte nötig.&quot;)
pl, po = max(np.ptp(lat) * .05, 1e-4), max(np.ptp(lon) * .05, 1e-4)
bbox = (lon.min() - po, lat.min() - pl, lon.max() + po, lat.max() + pl)
X, Y = np.meshgrid(np.linspace(bbox[0], bbox[2], n), np.linspace(bbox[3], bbox[1], n))
return griddata((lon, lat), val, (X, Y), method=&quot;cubic&quot;).astype(&quot;float32&quot;), bbox

def contour_lines(G, bbox, levels):
W, S, E, N = bbox
h, w = G.shape
gen = contourpy.contour_generator(np.linspace(W, E, w), np.linspace(S, N, h),
np.ma.masked_invalid(G[::-1]), line_type=&quot;Separate&quot;)
return [(lv, seg) for lv in levels for seg in gen.lines(lv) if len(seg) &gt; 3]
# ═════════════════════════════════════════════ Bilder &amp; Farben
def cmap(name):
return LinearSegmentedColormap.from_list(name, PALETTES[name])

def pal_rgb(name, k=11):
return [f&quot;rgb({int(r*255)},{int(g*255)},{int(b*255)})&quot; for r, g, b, _ in cmap(name)(np.linspace(0,
1, k))]

def gradient_html(name, h=10):
stops = &quot;,&quot;.join(f&quot;{c} {i*10}%&quot; for i, c in enumerate(pal_rgb(name)))
return f&quot;&lt;div style=&#39;height:{h}px;border-radius:5px;background:linear-
gradient(90deg,{stops})&#39;&gt;&lt;/div&gt;&quot;

def sat_image(b, kind):
&quot;&quot;&quot;Sentinel-2-Bild als RGBA: Echtfarben (B4/B3/B2) oder Falschfarben (B8/B4/B3).&quot;&quot;&quot;
arr = [b[k] for k in ((&quot;B04&quot;, &quot;B03&quot;, &quot;B02&quot;) if kind == &quot;Echtfarben&quot; else (&quot;B08&quot;, &quot;B04&quot;, &quot;B03&quot;))]
if kind == &quot;Echtfarben&quot;:
lims = [tuple(np.nanpercentile(np.stack(arr), [2, 98]))] * 3
else:
lims = [tuple(np.nanpercentile(a, [2, 98])) for a in arr]
rgb = np.dstack([np.clip((a - lo_) / (hi_ - lo_ + EPS), 0, 1) for a, (lo_, hi_) in zip(arr, lims)])
alpha = np.isfinite(rgb).all(axis=2).astype(float)
return (np.dstack([np.nan_to_num(rgb) ** 0.85, alpha]) * 255).astype(np.uint8)
# ═════════════════════════════════════════════ Export
def to_crs(lons, lats, choice):
lons, lats = np.asarray(lons, float), np.asarray(lats, float)
if choice.startswith(&quot;WGS84&quot;):
return lons, lats, &quot;EPSG:4326&quot;
if choice.startswith(&quot;LV95&quot;):
epsg = &quot;EPSG:2056&quot;
else:
zone = int((np.mean(lons) + 180) // 6) + 1
epsg = f&quot;EPSG:{(32600 if np.mean(lats) &gt;= 0 else 32700) + zone}&quot;
xs, ys = rio_transform(&quot;EPSG:4326&quot;, epsg, lons.tolist(), lats.tolist())
return np.array(xs), np.array(ys), epsg

def make_kml(df):
pm = &quot;&quot;.join(f&quot;&lt;Placemark&gt;&lt;name&gt;{r.ID}&lt;/name&gt;&lt;description&gt;Index
{r[&#39;Index&#39;]}&lt;/description&gt;&quot;
f&quot;&lt;Point&gt;&lt;coordinates&gt;{r.Lon},{r.Lat},0&lt;/coordinates&gt;&lt;/Point&gt;&lt;/Placemark&gt;&quot;
for _, r in df.iterrows())
return (&#39;&lt;?xml version=&quot;1.0&quot; encoding=&quot;UTF-8&quot;?&gt;&lt;kml
xmlns=&quot;http://www.opengis.net/kml/2.2&quot;&gt;&#39;
f&quot;&lt;Document&gt;&lt;name&gt;TerraScan Gipfel&lt;/name&gt;{pm}&lt;/Document&gt;&lt;/kml&gt;&quot;)

def make_gpx(df):

wp = &quot;&quot;
for _, r in df.iterrows():
ele = f&quot;&lt;ele&gt;{r[&#39;Höhe m&#39;]}&lt;/ele&gt;&quot; if np.isfinite(r[&quot;Höhe m&quot;]) else &quot;&quot;
wp += f&#39;&lt;wpt lat=&quot;{r.Lat}&quot; lon=&quot;{r.Lon}&quot;&gt;{ele}&lt;name&gt;{r.ID}&lt;/name&gt;&lt;desc&gt;Index
{r[&quot;Index&quot;]}&lt;/desc&gt;&lt;/wpt&gt;&#39;
return (&#39;&lt;?xml version=&quot;1.0&quot; encoding=&quot;UTF-8&quot;?&gt;&lt;gpx version=&quot;1.1&quot; creator=&quot;TerraScan
privat&quot; &#39;
f&#39;xmlns=&quot;http://www.topografix.com/GPX/1/1&quot;&gt;{wp}&lt;/gpx&gt;&#39;)

def build_export(objs, G, D, bbox, what, fmt, crs_opt, zval):
if what == &quot;Gipfelpunkte&quot;:
if objs.empty:
raise ValueError(&quot;Keine Gipfel gefunden – Schwelle senken.&quot;)
if fmt == &quot;KML&quot;:
return make_kml(objs).encode(), &quot;terrascan_gipfel.kml&quot;, &quot;application/vnd.google-
earth.kml+xml&quot;
if fmt == &quot;GPX&quot;:
return make_gpx(objs).encode(), &quot;terrascan_gipfel.gpx&quot;, &quot;application/gpx+xml&quot;
lons, lats = objs.Lon.to_numpy(), objs.Lat.to_numpy()
h, idxv, ids, tag = objs[&quot;Höhe m&quot;].to_numpy(float), objs[&quot;Index&quot;].to_numpy(float),
objs.ID.tolist(), &quot;gipfel&quot;
else:
W, S, E, N = bbox
hh, ww = G.shape
LON, LAT = np.meshgrid(W + (np.arange(ww) + .5) / ww * (E - W), N - (np.arange(hh) + .5)
/ hh * (N - S))
ok = np.isfinite(G)
lons, lats, idxv = LON[ok], LAT[ok], G[ok]
h = D[ok] if D is not None else np.full(ok.sum(), np.nan)
ids, tag = None, &quot;raster&quot;
use_h = zval.startswith(&quot;Gelände&quot;)
if use_h and not np.isfinite(h).any():
raise ValueError(&quot;Kein Höhenmodell vorhanden – Z-Wert &#39;Anomalie-Index&#39; wählen.&quot;)
x, y, epsg = to_crs(lons, lats, crs_opt)
dec = 8 if epsg == &quot;EPSG:4326&quot; else 3
df = pd.DataFrame({&quot;X&quot;: np.round(x, dec), &quot;Y&quot;: np.round(y, dec),
&quot;Z&quot;: np.round(h if use_h else idxv, 2)})
code = epsg.split(&quot;:&quot;)[1]
if fmt == &quot;XYZ&quot;:
return (df.dropna().to_csv(sep=&quot; &quot;, header=False, index=False).encode(),
f&quot;terrascan_{tag}_{code}.xyz&quot;, &quot;text/plain&quot;)
df = df.assign(Index=np.round(idxv, 1), Hoehe_m=np.round(h, 1))
if ids:

df.insert(0, &quot;ID&quot;, ids)
sep, mime = (&quot;\t&quot;, &quot;text/plain&quot;) if fmt == &quot;TXT&quot; else (&quot;,&quot;, &quot;text/csv&quot;)
return df.to_csv(sep=sep, index=False).encode(), f&quot;terrascan_{tag}_{code}.{fmt.lower()}&quot;,
mime
# ═════════════════════════════════════════════ 3D-Strukturmodell
def build_3d(G, dem, objs, bbox, pal, cut, hi, mode, view, sep, qs, zex):
h, w = G.shape
rows = max(3, int(round(h * qs / 100)))
x, y = np.linspace(0, 1, w), np.linspace(1, 0, h)[:rows]
a = np.nan_to_num(np.clip((G[:rows] - cut) / (hi - cut + EPS), 0, 1))
pcs = pal_rgb(pal)
cs_pal = [[i / 10, c] for i, c in enumerate(pcs)]
cs_top = [[0, &quot;#cfd8e3&quot;], [.08, &quot;#cfd8e3&quot;]] + [[.1 + .9 * i / 10, c] for i, c in enumerate(pcs)]
wire = mode == &quot;Drahtmodell&quot;
wire_c = lambda col: dict(x=dict(show=True, start=0, end=1, size=3 / w, color=col),
y=dict(show=True, start=0, end=1, size=3 / h, color=col))
tr = [go.Surface(
x=np.linspace(0, 1, 21), y=np.linspace(y[-1], 1, 21), z=np.zeros((21, 21)),
showscale=False,
colorscale=[[0, &quot;#232a36&quot;], [1, &quot;#232a36&quot;]], opacity=.95, hoverinfo=&quot;skip&quot;,
contours=dict(x=dict(show=True, start=0, end=1, size=.1, color=&quot;#2f6fa3&quot;),
y=dict(show=True, start=0, end=1, size=.1, color=&quot;#2f6fa3&quot;)))]
if mode == &quot;Relief&quot;:
d = dem[:rows] if dem is not None else G[:rows]
dn = np.nan_to_num((d - np.nanmin(d)) / (np.nanmax(d) - np.nanmin(d) + EPS) * .8)
tr.append(go.Surface(x=x, y=y, z=dn + .05, surfacecolor=a, cmin=0, cmax=1,
colorscale=cs_top,
showscale=False, hoverinfo=&quot;skip&quot;,
contours=dict(z=dict(show=True, start=.05, end=.85, size=.8 / 12,
color=&quot;#1f4e5a&quot;))))
else:
ztop = sep + a * .6
body = a &gt; .15
zcap = np.where(body, sep - .06, np.nan)
zbot = np.where(body, sep * (1 - .8 * a) - .04, np.nan)
for zz in ((zbot,) if wire else (zcap, zbot)):
tr.append(go.Surface(x=x, y=y, z=zz, surfacecolor=a, cmin=0, cmax=1,
colorscale=cs_pal,
showscale=False, opacity=.8, hoverinfo=&quot;skip&quot;, hidesurface=wire,
contours=wire_c(&quot;#fb923c&quot;) if wire else None))
top = dict(x=x, y=y, z=ztop, surfacecolor=a, cmin=0, cmax=1, colorscale=cs_top,
showscale=False, hoverinfo=&quot;skip&quot;)

if wire:
top.update(hidesurface=True, contours=wire_c(&quot;#7dd3fc&quot;))
elif mode == &quot;Untergrund&quot;:
top.update(opacity=.12)
else:
top.update(opacity=.85, contours=dict(z=dict(show=True, start=sep + .03, end=sep + .6,
size=.06, color=&quot;#1f4e5a&quot;)))
tr.append(go.Surface(**top))
W, S, E, N = bbox
lx, ly, lz, rx, ry, rz, dz, txt = [], [], [], [], [], [], [], []
for _, o in objs.head(12).iterrows():
c = int(round((o.Lon - W) / (E - W) * (w - 1)))
r = int(round((N - o.Lat) / (N - S) * (h - 1)))
if not (0 &lt;= r &lt; rows and 0 &lt;= c &lt; w):
continue
if mode == &quot;Relief&quot;:
zt = zb = dn[r, c] + .05
else:
zt, zb = ztop[r, c], max(sep * (1 - .8 * a[r, c]) - .04, .02)
lx += [x[c], x[c], None]; ly += [y[r], y[r], None]; lz += [zt + .12, zb, None]
rx.append(x[c]); ry.append(y[r]); rz.append(zt + .12); dz.append(zb); txt.append(o.ID)
if rx:
tr += [go.Scatter3d(x=lx, y=ly, z=lz, mode=&quot;lines&quot;, line=dict(color=&quot;#9ad1ff&quot;, width=3),
hoverinfo=&quot;skip&quot;),
go.Scatter3d(x=rx, y=ry, z=rz, mode=&quot;markers+text&quot;, text=txt, textposition=&quot;top
center&quot;,
textfont=dict(color=&quot;#e5e7eb&quot;, size=11), hoverinfo=&quot;text&quot;,
marker=dict(symbol=&quot;circle-open&quot;, size=9, color=&quot;#e8d9a0&quot;)),
go.Scatter3d(x=rx, y=ry, z=dz, mode=&quot;markers&quot;, hoverinfo=&quot;skip&quot;,
marker=dict(symbol=&quot;diamond&quot;, size=5, color=&quot;#ff6b6b&quot;))]
ym = (1 + y[-1]) / 2
tr.append(go.Scatter3d(x=[.5, .5, 1.07, -.07], y=[1.07, y[-1] - .07, ym, ym], z=[0] * 4,
mode=&quot;text&quot;,
text=[&quot;N&quot;, &quot;S&quot;, &quot;O&quot;, &quot;W&quot;], textfont=dict(color=&quot;#94a3b8&quot;, size=14),
hoverinfo=&quot;skip&quot;))
cams = {&quot;Isometrisch&quot;: dict(eye=dict(x=1.25, y=-1.45, z=.95)),
&quot;Abschnitt&quot;: dict(eye=dict(x=.01, y=-2.3, z=.2)),
&quot;Draufsicht&quot;: dict(eye=dict(x=0, y=0, z=2.4), up=dict(x=0, y=1, z=0)),
&quot;Darunter&quot;: dict(eye=dict(x=0, y=0, z=-2.4), up=dict(x=0, y=1, z=0))}
zmax = 1 if mode == &quot;Relief&quot; else sep + .75
fig = go.Figure(tr)

fig.update_layout(height=620, showlegend=False, paper_bgcolor=&quot;#070b12&quot;,
uirevision=view,
margin=dict(l=0, r=0, t=0, b=0),
scene=dict(xaxis=dict(visible=False), yaxis=dict(visible=False),
zaxis=dict(visible=False, range=[0, zmax]), bgcolor=&quot;#070b12&quot;,
camera=cams[view], aspectmode=&quot;manual&quot;,
aspectratio=dict(x=1, y=max(1 - y[-1], .1), z=.25 * zex * zmax)))
return fig

@st.dialog(&quot;�� TerraScan 3D-Strukturmodell&quot;, width=&quot;large&quot;)
def show_3d(G, dem, objs, bbox, pal, cut, hi):
c1, c2 = st.columns(2)
mode = c1.segmented_control(&quot;Modus&quot;, [&quot;Geschichtet&quot;, &quot;Untergrund&quot;, &quot;Relief&quot;,
&quot;Drahtmodell&quot;],
default=&quot;Geschichtet&quot;, key=&quot;m3d&quot;) or &quot;Geschichtet&quot;
view = c2.segmented_control(&quot;Ansicht&quot;, [&quot;Isometrisch&quot;, &quot;Abschnitt&quot;, &quot;Draufsicht&quot;, &quot;Darunter&quot;],
default=&quot;Isometrisch&quot;, key=&quot;v3d&quot;) or &quot;Isometrisch&quot;
s1, s2, s3 = st.columns(3)
sep = s1.slider(&quot;Schichttrennung&quot;, .5, 3.0, 1.4, .1, key=&quot;sep3d&quot;)
qs = s2.slider(&quot;Querschnitt %&quot;, 10, 100, 100, 5, key=&quot;qs3d&quot;)
zex = s3.slider(&quot;Z-Überhöhung&quot;, .2, 3.0, 1.1, .1, key=&quot;zx3d&quot;)
rng = f&quot; · Höhenspanne {np.nanmax(dem) - np.nanmin(dem):.0f} m&quot; if dem is not None else &quot;&quot;
st.caption(f&quot;{pal} · Index {cut:.0f}–{hi:.0f} · {len(objs)} Gipfel{rng}&quot;)
st.plotly_chart(build_3d(G, dem, objs, bbox, pal, cut, hi, mode, view, sep, qs, zex),
use_container_width=True,
config={&quot;displaylogo&quot;: False,
&quot;toImageButtonOptions&quot;: {&quot;format&quot;: &quot;png&quot;, &quot;filename&quot;: &quot;terrascan_3d&quot;, &quot;scale&quot;:
2}})
st.caption(&quot;�� PNG: Kamera-Symbol oben rechts · Untergrundkörper = schematisch
Darstellung &quot;
&quot;der Oberflächen-Anomalie, keine gemessene Tiefe.&quot;)
# ═════════════════════════════════════════════ State &amp; Callbacks
for k, v in dict(lat=47.5339, lon=7.7220, radius=350, profile=&quot;Mischstruktur&quot;, raw=None,
gps=False,
last_click=None, pending=None, focus=None, map_center=None, scan_now=False,
hits=[], map_ver=0, zoom=15).items():
st.session_state.setdefault(k, v)
if st.session_state.pending:
st.session_state.lat, st.session_state.lon = st.session_state.pending
st.session_state.pending = None

def bump_map():
st.session_state.map_ver += 1

def jump(la, lo, zoom=16):
st.session_state.update(lat=float(la), lon=float(lo), zoom=zoom, raw=None, focus=None)
bump_map()
if st.session_state.get(&quot;auto_scan&quot;):
st.session_state.scan_now = True

def on_search():
q = (st.session_state.get(&quot;search&quot;) or &quot;&quot;).strip()
if not q:
return
st.session_state.hit_sel = 0
c = parse_coords(q)
if c:
st.session_state.hits = []
jump(*c)
return
try:
hits = geocode(q)
except Exception as e:
st.session_state.hits = []
st.toast(f&quot;Ortssuche fehlgeschlagen: {e}&quot;, icon=&quot;⚠️&quot;)
return
st.session_state.hits = hits
if hits:
jump(hits[0][1], hits[0][2], hits[0][3])
else:
st.toast(&quot;Ort nicht gefunden – anders schreiben oder genauer angeben.&quot;, icon=&quot;⚠️&quot;)

def on_hit():
i = st.session_state.get(&quot;hit_sel&quot;, 0)
if i &lt; len(st.session_state.hits):
_, la, lo, z = st.session_state.hits[i]
jump(la, lo, z)

def on_quick():
res = parse_coords(st.session_state.quick)
if res:

jump(*res)
else:
st.toast(&quot;Koordinaten nicht erkannt&quot;, icon=&quot;⚠️&quot;)

def use_preset(p):
st.session_state.update(lat=p[&quot;lat&quot;], lon=p[&quot;lon&quot;], radius=p[&quot;radius&quot;], profile=p[&quot;profile&quot;],
focus=None, scan_now=True)
bump_map()

def set_focus(la, lo):
st.session_state.focus = (la, lo) if la is not None else None
bump_map()

def scan_here():
if st.session_state.map_center:
st.session_state.lat, st.session_state.lon = st.session_state.map_center
st.session_state.scan_now = True
# ═════════════════════════════════════════════ Sidebar
scan, upl = False, None
with st.sidebar:
st.markdown(&quot;## ��️ TerraScan *privat*&quot;)
t_k, t_h, t_g = st.tabs([&quot;�� Koordinaten&quot;, &quot;�� Heatmap&quot;, &quot;⛰️ Gipfel&quot;])
with t_k:
st.text_input(&quot;�� Ortssuche (weltweit) – Enter drücken&quot;, key=&quot;search&quot;
on_change=on_search,
placeholder=&quot;z. B. Pompeji, Zermatt, Machu Picchu …&quot;)
if len(st.session_state.hits) &gt; 1:
hits = st.session_state.hits
st.selectbox(&quot;Treffer&quot;, range(len(hits)), key=&quot;hit_sel&quot;, on_change=on_hit,
format_func=lambda i: hits[i][0], label_visibility=&quot;collapsed&quot;)
st.toggle(&quot;Nach Suche direkt scannen&quot;, key=&quot;auto_scan&quot;)
st.divider()
mode = st.radio(&quot;Generierungsmodus&quot;, [&quot;Satellitenscan&quot;, &quot;Manuelle Punktdaten&quot;],
horizontal=True)
st.text_input(&quot;Schnelle Koordinateneingabe (DD oder DMS)&quot;, key=&quot;quick&quot;,
on_change=on_quick,
placeholder=&quot;47.5339, 7.7220 oder 47°32&#39;02\&quot;N 7°43&#39;19\&quot;E&quot;)
c1, c2 = st.columns(2)
c1.number_input(&quot;Breitengrad (Lat)&quot;, key=&quot;lat&quot;, min_value=-90.0, max_value=90.0,
step=1e-4,

format=&quot;%.6f&quot;, on_change=bump_map)
c2.number_input(&quot;Längengrad (Lng)&quot;, key=&quot;lon&quot;, min_value=-180.0, max_value=180.0,
step=1e-4,
format=&quot;%.6f&quot;, on_change=bump_map)
if mode == &quot;Satellitenscan&quot;:
c3, c4 = st.columns(2)
c3.number_input(&quot;Scanradius (m)&quot;, min_value=100, max_value=5000, step=50,
key=&quot;radius&quot;)
c4.selectbox(&quot;Anomalieprofil&quot;, PROFILES, key=&quot;profile&quot;)
scan = st.button(&quot;�� Go &amp; Scan&quot;, type=&quot;primary&quot;, use_container_width=True)
else:
upl = st.file_uploader(&quot;CSV mit lat, lon, value&quot;, type=&quot;csv&quot;)
st.download_button(&quot;�� Vorlage&quot;, &quot;lat,lon,value\n47.5339,7.7220,12.5\n&quot;, &quot;vorlage.csv&quot;)
c5, c6 = st.columns(2)
c5.toggle(&quot;Auf Karte wählen&quot;, key=&quot;click_mode&quot;)
if c6.button(&quot;�� Mein GPS&quot;, use_container_width=True):
st.session_state.gps = True
with t_h:
hide_built = st.toggle(&quot;��️ Siedlungen &amp; Wasser ausblenden&quot;, True,
help=&quot;ESA WorldCover (2021): bebaute Flächen und Gewässer + ~20 m
Rand &quot;
&quot;werden ignoriert. Neue Gebäude/kleine Wege kennt die Karte nicht.&quot;)
sat_view = st.selectbox(&quot;��️ Satellitenbild zum Vergleich&quot;,
[&quot;Aus&quot;, &quot;Echtfarben&quot;, &quot;Falschfarben (Vegetation)&quot;],
help=&quot;Zeigt das Sentinel-2-Bild, das der Scan ausgewertet hat. &quot;
&quot;Falschfarben: gesunde Vegetation = rot.&quot;)
c1, c2 = st.columns(2)
show_heat = c1.toggle(&quot;Wärmeschicht&quot;, True)
show_cont = c2.toggle(&quot;Konturen&quot;, True)
c3, c4 = st.columns(2)
show_lbl = c3.toggle(&quot;Konturetiketten&quot;, False)
show_pins = c4.toggle(&quot;Spitzenstifte&quot;, True)
palette = st.selectbox(&quot;Surfer / Radar Farbpalette&quot;, list(PALETTES))
st.markdown(gradient_html(palette), unsafe_allow_html=True)
transp = st.slider(&quot;Hintergrundtransparenz-Grenze %&quot;, 0, 90, 28)
opacity = st.slider(&quot;Deckkraft der Schicht %&quot;, 10, 100, 88)
n_levels = st.slider(&quot;Anzahl der Konturebenen&quot;, 3, 25, 12)
res = st.selectbox(&quot;Rasterauflösung&quot;, [64, 96, 128, 192, 256], index=1,
format_func=lambda r: f&quot;{r} × {r}&quot;)
feature_m = st.slider(&quot;Strukturgrösse (m)&quot;, 20, 300, 60)
with st.expander(&quot;��️ Satellitendaten&quot;):
d_to = st.date_input(&quot;Bis&quot;, dt.date.today())
d_from = st.date_input(&quot;Von&quot;, dt.date.today() - dt.timedelta(days=365))

max_cloud = st.slider(&quot;Max. Wolken %&quot;, 0, 100, 20)
n_scenes = st.slider(&quot;Szenen (Median)&quot;, 1, 6, 3)
st.caption(&quot;Tropen/bewölkte Regionen: Zeitraum 2–3 Jahre, Wolken 40–60 %. &quot;
&quot;Schneeregionen: nur Sommermonate wählen.&quot;)
with t_g:
st.markdown(&quot;**Schnelle Regionen-Voreinstellungen**&quot;)
for name, p in PRESETS.items():
st.button(f&quot;�� **{name}** · {p[&#39;info&#39;]}&quot;, key=f&quot;pre_{name}&quot;, on_click=use_preset, args=(p,),
use_container_width=True)
thr = st.slider(&quot;Gipfel-Schwelle (Index)&quot;, 60, 250, 100, help=&quot;100 entspricht 2σ
Abweichung&quot;)
# ═════════════════════════════════════════════ GPS &amp; Daten laden
if st.session_state.gps:
from streamlit_js_eval import get_geolocation
loc = get_geolocation()
if loc and &quot;coords&quot; in loc:
st.session_state.pending = (loc[&quot;coords&quot;][&quot;latitude&quot;], loc[&quot;coords&quot;][&quot;longitude&quot;])
st.session_state.gps = False
bump_map()
st.rerun()
elif loc:
st.warning(&quot;GPS nicht verfügbar – Browserfreigabe prüfen.&quot;)
st.session_state.gps = False
lat, lon = st.session_state.lat, st.session_state.lon
radius, profile = int(st.session_state.radius), st.session_state.profile
if scan or st.session_state.scan_now:
st.session_state.scan_now, st.session_state.focus = False, None
with st.spinner(&quot;Lade Sentinel-2, Höhendaten &amp; Landbedeckung … (erster Scan 20–60 s)&quot;):
try:
b, dem, wc, sc, bbox = load_satellite(round(lat, 5), round(lon, 5), radius, str(d_from),
str(d_to), max_cloud, n_scenes)
st.session_state.raw = dict(kind=&quot;sat&quot;, bands=b, dem=dem, wc=wc, scenes=sc,
bbox=bbox, radius=radius)
bump_map()
except Exception as e:
st.error(f&quot;Scan fehlgeschlagen: {e}&quot;)
if mode == &quot;Manuelle Punktdaten&quot; and upl:
try:
g, bbox = grid_points(pd.read_csv(upl, sep=None, engine=&quot;python&quot;))
st.session_state.raw = dict(kind=&quot;pts&quot;, grid=g, bbox=bbox, scenes=None)
except Exception as e:

st.error(f&quot;CSV-Fehler: {e}&quot;)
raw, G, dem_s, objs, masked_pct = st.session_state.raw, None, None, pd.DataFrame(), None
lo = hi = cut = 0.0
if raw:
try:
if raw[&quot;kind&quot;] == &quot;sat&quot;:
bands, mask = raw[&quot;bands&quot;], None
if hide_built and raw.get(&quot;wc&quot;) is not None:
mask = build_mask(raw[&quot;wc&quot;])
masked_pct = 100 * mask.mean()
bands = {k: np.where(mask, np.nan, v) for k, v in bands.items()}
n = raw[&quot;bands&quot;][&quot;B04&quot;].shape[0]
idx = compute_index(bands, raw[&quot;dem&quot;], profile, 2 * raw[&quot;radius&quot;] / n, feature_m)
if mask is not None:
idx[mask] = np.nan
dem_s = resample(raw[&quot;dem&quot;], res)
else:
idx = 50 + 25 * robust_z(raw[&quot;grid&quot;])
dem_s = resample(raw[&quot;grid&quot;], res)
if not np.isfinite(idx).any():
raise ValueError(&quot;Alles ausgeblendet – Schalter &#39;Siedlungen &amp; Wasser ausblenden&#39;
ausschalten.&quot;)
G = resample(idx, res)
lo = float(np.nanmin(G))
hi = max(float(np.nanpercentile(G, 99.9)), lo + 1)
cut = lo + transp / 100 * (hi - lo)
objs = detect_objects(G, dem_s, raw[&quot;bbox&quot;], thr)
except Exception as e:
st.error(f&quot;Analyse-Fehler: {e}&quot;)
G = None
# ═════════════════════════════════════════════ Kopfleiste &amp; Karte
top = st.columns([3, 1.3, 1.1])
base = top[0].radio(&quot;Karte&quot;, list(BASEMAPS), horizontal=True, label_visibility=&quot;collapsed&quot;)
top[1].button(&quot;�� Diesen Bereich scannen&quot;, on_click=scan_here, use_container_width=True)
if top[2].button(&quot;�� 3D-Oberfläche&quot;, type=&quot;primary&quot;, use_container_width=True):
if G is None:
st.toast(&quot;Bitte zuerst scannen&quot;, icon=&quot;ℹ️&quot;)
else:
show_3d(G, dem_s, objs, raw[&quot;bbox&quot;], palette, cut, hi)
focus = st.session_state.focus
m = folium.Map(focus or [lat, lon], zoom_start=19 if focus else st.session_state.zoom,

tiles=None, max_zoom=21, control_scale=True)
for url, attr in BASEMAPS[base]:
folium.TileLayer(url, attr=attr, max_zoom=21, max_native_zoom=18).add_to(m)
MousePosition(position=&quot;bottomleft&quot;, separator=&quot;, &quot;, num_digits=6).add_to(m)
if raw:
W, S, E, N = raw[&quot;bbox&quot;]
if sat_view != &quot;Aus&quot; and raw[&quot;kind&quot;] == &quot;sat&quot;:
kind = &quot;Echtfarben&quot; if sat_view == &quot;Echtfarben&quot; else &quot;Falschfarben&quot;
folium.raster_layers.ImageOverlay(sat_image(raw[&quot;bands&quot;], kind), [[S, W], [N, E]],
opacity=1).add_to(m)
if G is not None:
if show_heat:
rgba = cmap(palette)(np.nan_to_num(np.clip((G - lo) / (hi - lo), 0, 1)))
rgba[..., 3] = np.isfinite(G) &amp; (G &gt;= cut)
folium.raster_layers.ImageOverlay((rgba * 255).astype(np.uint8), [[S, W], [N, E]],
opacity=opacity / 100).add_to(m)
if show_cont or show_lbl:
lines = contour_lines(G, raw[&quot;bbox&quot;], np.linspace(cut, hi, n_levels + 2)[1:-1])
if show_cont:
for lv, seg in lines:
folium.PolyLine(seg[:, ::-1].tolist(), color=&quot;#e2f3ff&quot;, weight=1, opacity=.75).add_to(m)
if show_lbl:
best = {}
for lv, seg in lines:
if len(seg) &gt; len(best.get(lv, [])):
best[lv] = seg
for lv, seg in best.items():
p = seg[len(seg) // 2]
folium.Marker([p[1], p[0]], icon=folium.DivIcon(icon_size=(40, 14), icon_anchor=(20,
7), html=(
f&quot;&lt;div style=&#39;color:#fff;font:10px monospace;text-shadow:0 0 3px
#000&#39;&gt;{lv:.0f}&lt;/div&gt;&quot;))).add_to(m)
if raw[&quot;kind&quot;] == &quot;sat&quot;:
folium.Circle([(S + N) / 2, (W + E) / 2], raw[&quot;radius&quot;], color=&quot;#00e5ff&quot;, weight=1,
dash_array=&quot;6&quot;).add_to(m)
if show_pins:
for _, r in objs.iterrows():
folium.CircleMarker([r.Lat, r.Lon], 4, color=&quot;white&quot;, weight=1, fill=True,
fill_color=&quot;#ff2d55&quot;,
fill_opacity=1, tooltip=f&quot;{r.ID} · Index {r[&#39;Index&#39;]} · {r[&#39;Fläche m²&#39;]}
m²&quot;).add_to(m)
folium.Marker([r.Lat, r.Lon], icon=folium.DivIcon(icon_size=(110, 18), icon_anchor=(-8,
18), html=(

f&quot;&lt;div style=&#39;background:rgba(0,0,0,.75);color:#fff;font:11px monospace;padding:1px
5px;&quot;
f&quot;border-radius:3px;display:inline-block;white-space:nowrap&#39;&gt;{r.ID}
{r[&#39;Index&#39;]:.1f}&lt;/div&gt;&quot;))).add_to(m)
if not focus:
m.fit_bounds([[S, W], [N, E]])
folium.Marker([lat, lon], tooltip=&quot;Scanpunkt&quot;, icon=folium.Icon(icon=&quot;crosshairs&quot;,
prefix=&quot;fa&quot;)).add_to(m)
out = st_folium(m, height=640, use_container_width=True, returned_objects=[&quot;last_clicked&quot;,
&quot;center&quot;],
key=f&quot;map_{st.session_state.map_ver}&quot;)
if out:
if out.get(&quot;center&quot;):
st.session_state.map_center = (round(out[&quot;center&quot;][&quot;lat&quot;], 6), round(out[&quot;center&quot;][&quot;lng&quot;], 6))
if out.get(&quot;last_clicked&quot;):
pt = (round(out[&quot;last_clicked&quot;][&quot;lat&quot;], 6), round(out[&quot;last_clicked&quot;][&quot;lng&quot;], 6))
if pt != st.session_state.last_click:
st.session_state.last_click = pt
if st.session_state.click_mode:
st.session_state.pending = pt
st.rerun()
if G is not None:
st.markdown(f&quot;&lt;div style=&#39;font:12px monospace;display:flex;justify-content:space-between&#39;&gt;&quot;
f&quot;&lt;span&gt;{lo:.1f}&lt;/span&gt;&lt;span&gt;{(lo + hi) / 2:.1f}&lt;/span&gt;&lt;span&gt;{hi:.1f}&lt;/span&gt;&lt;/div&gt;&quot;
+ gradient_html(palette), unsafe_allow_html=True)
info = f&quot;Zentrum {lat:.6f}, {lon:.6f}&quot;
if masked_pct is not None:
info += f&quot; · {masked_pct:.0f} % als Siedlung/Wasser ausgeblendet&quot;
elif raw and raw[&quot;kind&quot;] == &quot;sat&quot; and hide_built and raw.get(&quot;wc&quot;) is None:
info += &quot; · ⚠️ Landbedeckung nicht verfügbar – kein Filter aktiv&quot;
st.caption(info + &quot; · Daten: Copernicus Sentinel-2 &amp; DEM GLO-30, © ESA WorldCover
(Microsoft Planetary &quot;
&quot;Computer) · Ortssuche: © OpenStreetMap-Mitwirkende&quot;)
# ═════════════════════════════════════════════ Gipfel-Tab
(Ergebnisse &amp; Export)
with t_g:
if G is None:
st.info(&quot;Noch kein Scan – Ort suchen und scannen oder Voreinstellung wählen.&quot;)
else:
W, S, E, N = raw[&quot;bbox&quot;]
km2 = (E - W) * 111.32 * math.cos(math.radians((S + N) / 2)) * (N - S) * 111.32

a1, a2, a3 = st.columns(3)
a1.metric(&quot;Ø&quot;, f&quot;{np.nanmean(G):.1f}&quot;)
a2.metric(&quot;Max.&quot;, f&quot;{np.nanmax(G):.1f}&quot;)
a3.metric(&quot;Fläche&quot;, f&quot;{km2:.2f} km²&quot;)
st.markdown(f&quot;**Erkannte Anomaliespitzen ({len(objs)})**&quot;)
if focus:
st.button(&quot;↩️ Gesamtansicht&quot;, on_click=set_focus, args=(None, None),
use_container_width=True)
for _, o in objs.iterrows():
hgt = f&quot; · {o[&#39;Höhe m&#39;]:.0f} m ü. M.&quot; if np.isfinite(o[&quot;Höhe m&quot;]) else &quot;&quot;
st.button(f&quot;**{o.ID} · Peak Focus** — {o[&#39;Index&#39;]:.1f}{hgt} \n{o.Lat:.6f}, {o.Lon:.6f}&quot;,
key=f&quot;pk_{o.ID}&quot;, on_click=set_focus, args=(o.Lat, o.Lon),
use_container_width=True)
st.divider()
st.markdown(&quot;**�� Export – z. B. für deine LiDAR-App**&quot;)
e1, e2 = st.columns(2)
what = e1.selectbox(&quot;Inhalt&quot;, [&quot;Gipfelpunkte&quot;, &quot;Heatmap-Raster&quot;])
fmt = e2.selectbox(&quot;Format&quot;, [&quot;XYZ&quot;, &quot;TXT&quot;, &quot;CSV&quot;] + ([&quot;KML&quot;, &quot;GPX&quot;] if what ==
&quot;Gipfelpunkte&quot; else []))
crs_opt, zval = CRS_OPTS[0], &quot;Geländehöhe (m)&quot;
if fmt in (&quot;XYZ&quot;, &quot;TXT&quot;, &quot;CSV&quot;):
crs_opt = st.selectbox(&quot;Koordinatensystem&quot;, CRS_OPTS)
zval = st.radio(&quot;Z-Wert&quot;, [&quot;Geländehöhe (m)&quot;, &quot;Anomalie-Index&quot;], horizontal=True)
else:
st.caption(&quot;KML/GPX verwenden immer WGS84 (Standard für Google Earth &amp; GPS).&quot;)
try:
data, fname, mime = build_export(objs, G, dem_s, raw[&quot;bbox&quot;], what, fmt, crs_opt, zval)
st.download_button(f&quot;⬇️ {fname}&quot;, data, fname, mime, use_container_width=True)
except Exception as e:
st.warning(f&quot;Export nicht möglich: {e}&quot;)
if raw.get(&quot;scenes&quot;):
st.caption(&quot;Verwendete Satellitenszenen&quot;)
st.dataframe(pd.DataFrame(raw[&quot;scenes&quot;]), hide_index=True)
