"""Correct ATLAS asteroid positions (T05, T08, M22, W68, R17, star catalogue "Gaia2") for the star motion since 2015.5.

correct(ra, dec, jd) -> ra, dec in degrees. Nothing is fitted: the average motion of ordinary stars
(Gaia DR3, magnitude 14 to 18) in the 3.7 degree patch around the asteroid, times the years since 2015.5.
Use: python fix_atlas.py RA DEC JD
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
_m = np.genfromtxt(os.path.join(HERE, "star_motion_map.csv"), delimiter=",", names=True)
MOTION = np.full((3072, 2), np.nan)                      # mas per year: RA times cos(Dec), Dec
MOTION[_m["hp"].astype(int)] = np.c_[_m["a"], _m["d"]]


def patch(ra, dec, ns=16):
    """HEALPix number, nested order"""
    ra, dec = np.atleast_1d(ra).astype(float), np.atleast_1d(dec).astype(float)
    z = np.sin(np.radians(dec)); tt = (np.radians(ra) % (2 * np.pi)) / (np.pi / 2); za = abs(z); eq = za <= 2 / 3
    t1, t2 = ns * (.5 + tt), ns * z * .75
    jp, jm = np.floor(t1 - t2).astype(int), np.floor(t1 + t2).astype(int); fp, fm = jp // ns, jm // ns
    fe = np.where(fp == fm, (fp & 3) + 4, np.where(fp < fm, fp & 3, (fm & 3) + 8)); xe = jm & (ns - 1); ye = ns - (jp & (ns - 1)) - 1
    nt = np.minimum(tt.astype(int), 3); tp = tt - nt; tm = ns * np.sqrt(3 * (1 - za))
    a = np.minimum((tp * tm).astype(int), ns - 1); b = np.minimum(((1 - tp) * tm).astype(int), ns - 1)
    f = np.where(eq, fe, np.where(z >= 0, nt, nt + 8)); x = np.where(eq, xe, np.where(z >= 0, ns - b - 1, a)); y = np.where(eq, ye, np.where(z >= 0, ns - a - 1, b))
    p = np.zeros(len(z), int)
    for i in range(12):
        p |= ((x >> i) & 1) << (2 * i) | ((y >> i) & 1) << (2 * i + 1)
    return p + f * ns * ns


def correct(ra, dec, jd):
    ra, dec, jd = np.atleast_1d(ra).astype(float), np.atleast_1d(dec).astype(float), np.atleast_1d(jd).astype(float)
    years = 2000 + (jd - 2451545.0) / 365.25 - 2015.5
    m = MOTION[patch(ra, dec)] * years[:, None] / 3.6e6
    return ra + m[:, 0] / np.cos(np.radians(dec)), dec + m[:, 1]


if __name__ == "__main__":
    r, d = correct(*[float(x) for x in sys.argv[1:4]])
    print("%.7f %.7f" % (r[0], d[0]))
