import sys,glob,pickle,numpy as np; sys.path.insert(0,'F:/Lopside/referee2'); from geom import pole,ang; src=open('ztfget3.py').read().split('from scipy')[0]; exec(src)
Q=pickle.load(open('axes.pkl','rb')); out=[]
for u in Q:
    for f in sorted(glob.glob(f'F:/Lopside/tess/lc/{u}_*.pkl')):
        o=pickle.load(open(f,'rb')); t=o['t']; k=np.isfinite(o['F']); a,b=t[k].min(),t[k].max(); 
        if a<1e5: a+=2457000; b+=2457000
        O=hzv(u,a-.01,b+1.01,'500@-95','1d'); s=hzv(u,a-.01,b+1.01,'500@10','1d'); s=s[:len(O)]; i=[0,len(O)-1]; E=-O[i,1:]/np.linalg.norm(O[i,1:],axis=1)[:,None]; S=-s[i,1:]/np.linalg.norm(s[i,1:],axis=1)[:,None]; tx=[]
        for m,(sr,h) in Q[u].items():
            l,b_,P=[float(v) for v in h.split()]; p=pole(l,b_); x,y=ang(p,E),ang(p,S); tx.append('(%.0f,%.0f) obs %.0f..%.0f sun %.0f..%.0f gap %.0f'%(l,b_,x[0][0],x[0][1],y[0][0],y[0][1],((y[1]-x[1]+180)%360-180).mean()))
        print(u,'s%d cam%d ccd%d'%(o['s'],o['cam'],o['ccd']),'%.1f d %.1f'%(a-2450000,b-a),'V %.1f'%np.nanmedian(o['V']),'| '.join(tx),flush=True)
