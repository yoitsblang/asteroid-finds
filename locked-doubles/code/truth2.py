import sys; sys.path.insert(0,'F:/Lopside'); from lc import *; import glob,csv,pickle; from build import spin,A
S,H,T=pickle.load(open('F:/Lopside/raw1001.pkl','rb')); R=np.concatenate([np.load(f) for f in sorted(glob.glob('F:/Lopside/rows/*.npy'))])
for nm,u,ra,de,W0,Wd,tenc in(('ida',243,348.76,87.10,265.95,-1864.6280070,2449228.2),('gaspra',951,9.47,26.70,83.67,1226.9114850,2448559.4)):
    ra,de=np.radians(ra),np.radians(de); z=np.array([np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)]); Q=np.array([-np.sin(ra),np.cos(ra),0]); N=np.cross(z,Q); r=R[R[:,0].astype(int)==u]; tm=np.median(r[:,1])
    for (a,m),s in S.items():
        if A.get(a)!=u: continue
        sp=spin(s); M=frame(sp['lam'],sp['bet'])
        def D(t): g=np.radians(sp['phi0'])+2*np.pi*(t-sp['jd0'])/(sp['P']/24); x=M@np.array([np.cos(g),np.sin(g),0]); return np.degrees(np.arctan2(x@N,x@Q))
        W=lambda t:W0+Wd*(t-2451545.0); c=(D(tenc)-W(tenc)+180)%360-180; g=((D(tm)-W(tm))-c+180)%360-180; print(nm,'model',m,'pole %.0f %.0f P %.6f'%(sp['lam'],sp['bet'],sp['P']),'pole angle to the IAU pole %.0f'%np.degrees(np.arccos(M[:,2]@z)),'| drift of the published meridian until the Gaia years: %+.0f degrees'%g, '| 1e-6 h period error = %.1f deg'%(1e-6/sp['P']*360*(tm-tenc)/(sp['P']/24)))
