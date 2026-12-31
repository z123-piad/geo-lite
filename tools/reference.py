"""Generate deterministic reference vectors. Requires pyproj only during regeneration."""
from pathlib import Path
from random import Random
from pyproj import Geod, Transformer, CRS

rng = Random(20261231)
base = Path(__file__).resolve().parents[1]/'src/test/resources'
with (base/'projection.csv').open('w') as output:
    for code in [*range(4491,4555),*range(32601,32661),*range(32701,32761)]:
        crs = CRS.from_epsg(code)
        tr = Transformer.from_crs(crs.geodetic_crs, crs, always_xy=True)
        meridian = crs.coordinate_operation.params[1].value
        for i in range(10):
            delta = (1.5 if 4513<=code<=4554 else 3)
            lon = meridian + ([-delta,0,delta][i] if i<3 else rng.uniform(-delta,delta))
            lat = rng.uniform(0,84) if code<32700 else rng.uniform(-80,0)
            print(code,lon,lat,*tr.transform(lon,lat),sep=',',file=output)
with (base/'earth.csv').open('w') as output:
    for name,ell in [('WGS84','WGS84'),('CGCS2000','GRS80')]:
        tr=Transformer.from_pipeline(f'+proj=cart +ellps={ell}')
        g=Geod(ellps=ell)
        for i in range(120):
            lon,lat,h=rng.uniform(-180,180),rng.uniform(-89.999,89.999),rng.uniform(-500,9000)
            lon2,lat2=rng.uniform(-180,180),rng.uniform(-89.99,89.99)
            az,_,d=g.inv(lon,lat,lon2,lat2)
            print(name,lon,lat,h,*tr.transform(lon,lat,h),lon2,lat2,az%360,d,sep=',',file=output)

# Stress the local transverse Mercator domain, including both sides of the dateline.
with (base/'projection-edges.csv').open('w') as output:
    for code in (4547, 4526, 32660, 32701):
        crs = CRS.from_epsg(code)
        tr = Transformer.from_crs(crs.geodetic_crs, crs, always_xy=True)
        meridian = crs.coordinate_operation.params[1].value
        for delta in (-12, -3, 0, 3, 12):
            lon = (meridian + delta + 180) % 360 - 180
            for lat in (-89.9, -80, -0.000001, 0, 20, 84, 89.9):
                print(code, lon, lat, *tr.transform(lon, lat, errcheck=True), sep=',', file=output)
