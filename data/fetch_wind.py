"""Download hourly ERA5 wind (Open-Meteo archive API, 2015-2024) and build speed-weighted 16-sector wind roses.
Frozen copies of the downloaded JSON are already in this folder; run with --rose-only to rebuild *_rose.npy from them.
Rose: share of wind FROM each of 16 sectors (sector k = round(direction/22.5) mod 16), weighted by wind speed."""
import json,sys,urllib.request,numpy as np
PTS={'dublin':(53.25,-6.25),'cork':(52.0,-8.5),'galway':(53.25,-9.0),'limerick':(52.75,-8.75),'waterford':(52.25,-7.0)}
URL='https://archive-api.open-meteo.com/v1/archive?latitude={}&longitude={}&start_date=2015-01-01&end_date=2024-12-31&hourly=wind_speed_10m,wind_direction_10m&timezone=GMT'
def rose(d):
    h=d['hourly']; ws=np.array(h['wind_speed_10m'],float); wd=np.array(h['wind_direction_10m'],float)
    ok=~(np.isnan(ws)|np.isnan(wd)); b=np.round(wd[ok]/22.5).astype(int)%16
    r=np.bincount(b,ws[ok],16); return r/r.sum()
for c,(la,lo) in PTS.items():
    if '--rose-only' not in sys.argv:
        d=json.load(urllib.request.urlopen(URL.format(la,lo))); json.dump(d,open(f'wind/{c}.json','w'))
    d=json.load(open(f'wind/{c}.json')); np.save(f'wind/{c}_rose.npy',rose(d)); print(c,'ok')
