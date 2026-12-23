"""Pan-STARRS sources within 12 arcsec of a sky position. usage: bgstar.py RA DEC"""
import sys,csv,io,urllib.request,numpy as np
a,d=float(sys.argv[1]),float(sys.argv[2])
for t,c in (('mean','raMean,decMean,gMeanPSFMag,rMeanPSFMag,iMeanPSFMag,rMeanKronMag'),('stack','raStack,decStack,gPSFMag,rPSFMag,iPSFMag,rKronMag')):
    R=list(csv.DictReader(io.StringIO(urllib.request.urlopen(f'https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/{t}.csv?ra={a}&dec={d}&radius=0.0034&columns=[{c}]',timeout=50).read().decode()))); K=c.split(',')
    for r in R: x,y=(float(r[K[0]])-a)*np.cos(np.radians(d))*3600,(float(r[K[1]])-d)*3600; print(t,'%.1f" at %.0f deg'%(np.hypot(x,y),np.degrees(np.arctan2(x,y))%360),' '.join(k[:1]+r[k][:5] for k in K[2:]))
