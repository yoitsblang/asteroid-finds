"""own aperture sums. Star background: per pixel, straight line in time between the frames before and after the asteroid was near (mean with outliers cut), not a median over both.
frame background: median of the ring in that frame. also two 'ghost' apertures beside the track"""
import sys,json,numpy as np,pickle; sys.path.insert(0,'F:/AsteroidPairs/tess'); from tessast import Cube
def load(tag):
    n,s,cam,ccd=map(int,tag.split('_')); D='F:/Lopside/referee/tess/'; m=json.load(open(D+f'meta_{tag}.json')); c=Cube(s,cam,ccd); f0,f1=m['f0'],m['f1']; P={}
    for r,a,b in m['runs']:
        try: v=np.load(D+f'px_{tag}/{r}_{a}_{b}_{f0}_{f1}.npy')
        except FileNotFoundError: continue
        for k in range(b-a): P[(r,a+k)]=v[k]
    t=(c.t0+c.t1)/2; idx=np.arange(len(t)); g=np.isfinite(t)&(t>0); bt=np.interp(idx,idx[g],t[g]); bc=np.where(np.isfinite(c.bc),c.bc,0.); tdb=bt+2457000-bc; E=np.load(D+f'eph_{tag}.npy'); I=lambda k:np.interp(tdb,E[:,0],E[:,k]); x,y=c.px(I(1),I(2)); s_=slice(f0,f1+1); return dict(P=P,t=tdb[s_],q=c.q[s_].astype(int),x=x[s_],y=y[s_],V=I(3)[s_],dist=I(4)[s_],ph=I(5)[s_],good=g[s_],bjd=bt[s_])
def curve(d,rad=2.1,shift=(0.,0.),win=.35,useq=True,ring=True):
    P,t=d['P'],d['t']; x,y=d['x']+shift[0],d['y']+shift[1]; v=np.median(np.hypot(np.diff(d['x']),np.diff(d['y']))/np.diff(t)); clear=5.0/v; ok=d['good']&((d['q']==0)|(not useq)); F=np.full(len(t),np.nan); S=F.copy(); R=F.copy()
    for f in np.where(ok)[0]:
        a=[];w=[];o=[];st=[]; cx,cy=int(np.floor(x[f]+.5)),int(np.floor(y[f]+.5)); near=(abs(t-t[f])<clear+win)&(abs(t-t[f])>clear)&ok; B=near&(t<t[f]); A=near&(t>t[f]); nb,na=B.sum(),A.sum()
        if nb+na<8: continue
        for j in range(-5,6):
            for i in range(-5,6):
                p=P.get((cy+j,cx+i)); r=np.hypot(cx+i-x[f],cy+j-y[f])
                if p is None or r>6: continue
                def cm(z):
                    m=np.median(z); s=1.4826*np.median(abs(z-m))+1e-6; return z[abs(z-m)<3*s].mean()
                if nb>=4 and na>=4: ba,aa=cm(p[B]),cm(p[A]); u=(t[f]-t[B].mean())/(t[A].mean()-t[B].mean()); z=ba+(aa-ba)*u
                else: z=cm(p[near])
                k=np.clip(rad+.5-r,0,1); dv=p[f]-z
                if k>0: a.append(dv*k); w.append(k); st.append(z)
                elif r>3.4: o.append(dv)
        if len(w)<8 or (ring and len(o)<12): continue
        bg=np.median(o) if ring else 0.; F[f]=sum(a)-bg*sum(w); S[f]=max(st); R[f]=1.4826*np.median(abs(np.array(o)-bg)) if len(o) else np.nan
    return F,S,R
if __name__=='__main__':
    tag=sys.argv[1]; d=load(tag); print('pixels',len(d['P']),'frames',len(d['t']),'bad quality',(d['q']!=0).sum()); O=dict(t=d['t'],q=d['q'],V=d['V'],dist=d['dist'],ph=d['ph'],x=d['x'],y=d['y'])
    vx,vy=np.median(np.diff(d['x'])),np.median(np.diff(d['y'])); h=np.hypot(vx,vy); px,py=-vy/h,vx/h
    for nm,kw in dict(main={},small=dict(rad=1.5),big=dict(rad=2.8),noring=dict(ring=False),allq=dict(useq=False),ghost1=dict(shift=(3.6*px,3.6*py)),ghost2=dict(shift=(-3.6*px,-3.6*py))).items(): O[nm],O[nm+'_S'],O[nm+'_R']=curve(d,**kw); print(nm,'n',np.isfinite(O[nm]).sum(),'median %.1f'%np.nanmedian(O[nm]),flush=True)
    pickle.dump(O,open(f'F:/Lopside/referee/tess/lc_{tag}.pkl','wb'))
