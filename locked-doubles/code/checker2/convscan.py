import sys; sys.path.insert(0,'F:/Lopside/referee2'); from convex import *
t=time.time(); 
for lab,secs in (('70+71+90+91',None),('70+71',[70,71]),('71',[71])):
    d=Data(1365,ztf=False,secs=secs); R=[]; th=sph(160)
    for v in th:
        b=np.degrees(np.arcsin(v[2])); l=np.degrees(np.arctan2(v[1],v[0]))%360
        try: chi,g,r,kk=solve(d,l,b,31.466,0.,it=3); R.append((chi,l,b,0.,31.466))
        except Exception as e: pass
    R.sort(); best=R[:5]
    rng=np.random.default_rng(1); cur=best[0]; st=1.
    cands=[]
    for z in best[:3]:
        cur=z; st=1.
        for q in range(120):
            y=(cur[1]+rng.normal()*8*st,np.clip(cur[2]+rng.normal()*8*st,-89,89),max(0,cur[3]+rng.normal()*.05*st),cur[4]+rng.normal()*.003*st)
            try: chi=solve(d,y[0],y[1],y[3],y[2],it=3)[0]
            except Exception: continue
            if chi<cur[0]: cur=(chi,*y)
            else: st=max(.05,st*.97)
        cands.append(cur)
    c=min(cands); chi,g,r,kk=solve(d,c[1],c[2],c[4],c[3]); print(lab,'grid best',[tuple(np.round(b,1)) for b in best],'\n   refined',np.round(c,3),'chi2 %.0f n %d'%(chi,len(r)),{int(s):round(float(r[d.g==s].std()),4) for s in np.unique(d.g)},'KKT',kk,'%.0f s'%(time.time()-t),flush=True)
