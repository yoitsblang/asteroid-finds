"""build d_N.npy (phase bins of my own TESS curves with geometry). m7.py n s:Psyn:nseg:db ..."""
import sys; n=int(sys.argv[1]); spec=[a.split(':') for a in sys.argv[2:]]; import numpy as np,pickle; O=[]
src=open('F:/Lopside/referee3/a7.py').read().split("if __name__=='__main__'")[0]
for s_,Ps,ns,db in spec:
    sys.argv=['a7.py',str(n),s_]; g={}; exec(src,g); s=int(s_); Ps=float(Ps); ns=int(ns); db=float(db)
    if (n,s)==(34873,56): g['BGL']=330.
    D0=g['raw'](1); D,kp,sc,sl=g['clean'](D0,Ps,full=True); T,f,e,pid=D.T; f=f/sl; e=e/sl
    o=g['o']; X=np.column_stack([o['al'],o['E'],o['S']]); t=o['t']-2460000; ed=np.percentile(T,np.linspace(0,100,ns+1)); sg=np.clip(np.searchsorted(ed,T,side='right')-1,0,ns-1); m=0
    for q in range(ns):
        z=sg==q; tm=T[z].mean(); u=T[z]*24/Ps; b=np.floor((u%1)/db).astype(int)
        for v in np.unique(b):
            h=b==v; ff=f[z][h]
            if len(ff)<3: continue
            mf=ff.mean(); er=max(np.median(e[z])/len(ff)**.5,ff.std()/len(ff)**.5*.8); uu=(u[h]%1).mean(); N=np.round(tm*24/Ps-uu); tt=(N+uu)*Ps/24; O.append([tt+2460000,-2.5*np.log10(mf),1.0857*er/mf,*[np.interp(tt,t,X[:,j]) for j in range(7)],s,q]); m+=1
    H=np.array(O); print(n,s,'bins',m,'median error',np.median(H[H[:,10]==s,2]).round(4),'kept',round(kp,3))
np.save(f'F:/Lopside/referee3/d_{n}.npy',np.array(O))
