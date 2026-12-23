"""Whole pictures at a time: every asteroid bright enough, and the stars of each chip. whole.py order.npy outdir part of seconds. One file per 100 pictures."""
import sys,numpy as np,pickle,time,os; from dl import sql; from fast import C1,C2,load,num
ORD=np.load(sys.argv[1]); out=sys.argv[2]; p0,pn=int(sys.argv[3]),int(sys.argv[4]); lim=float(sys.argv[5]); os.makedirs(out,exist_ok=True); EX=load(); Z=np.load('hits/good.npz'); H=Z['H']; o=np.argsort(H[:,0],kind='stable'); H=H[o]; E=H[:,0].astype(int); del Z
f=f'{out}/w{p0}.pkl'; D=pickle.load(open(f,'rb')) if os.path.exists(f) else {}; t=time.time(); last=t; n=0; bad=0; nm=0
SW=" and class_star>0.8 and flags=0 and magerr_aper8<0.03 and mag_aper4>15.5"
for e in ORD[p0::pn]:
    e=int(e)
    if e in D: continue
    if time.time()-t>lim: break
    a,b=np.searchsorted(E,[e,e+1]); I=range(a,b); name=EX[e]['exposure']; T=[]
    try:
        for q in range(a,b,120):
            w=' or '.join(f"(ra+0 between {H[i,2]-.0019/np.cos(np.radians(H[i,3])):.5f} and {H[i,2]+.0019/np.cos(np.radians(H[i,3])):.5f} and dec+0 between {H[i,3]-.0019:.5f} and {H[i,3]+.0019:.5f})" for i in range(q,min(b,q+120))); T+=sql(f"select {C1[9:]} from nsc_dr2.meas where exposure='{name}' and ({w})",90,3)
        if len(T)<.12*(b-a): D[e]={}; n+=1; continue
        S=sql(f"select ccdnum,{C2[9:]} from nsc_dr2.meas where exposure='{name}'{SW} group by ccdnum",90,3)
    except Exception as x: bad+=1; print('ERR',name,str(x)[:100],flush=True); time.sleep(5); continue
    st={int(float(s['ccdnum'])):{'s_'+k:num(v) for k,v in s.items() if k!='ccdnum'} for s in S}; R={}
    if T:
        P=np.array([(num(z['ra']),num(z['dec'])) for z in T])
        for i in I:
            c=np.cos(np.radians(H[i,3])); d=np.hypot((P[:,0]-H[i,2])*c,P[:,1]-H[i,3])*3600; j=int(np.argmin(d))
            if d[j]>2.2: continue
            z=T[j]; g=np.hypot((P[:,0]-P[j,0])*c,P[:,1]-P[j,1])*3600; r={k:num(v) for k,v in z.items() if k!='objectid'}; r.update(oid=z['objectid'],off=float(d[j]),nb=[(float(g[k]),num(T[k]['mag_auto'])-r['mag_auto']) for k in np.where((g<7.5)&(np.arange(len(T))!=j))[0]],J=H[i]); r.update(st.get(int(r['ccdnum']),{'s_n':0})); R[int(H[i,1])]=r
    D[e]=R; n+=1; nm+=len(R)
    if time.time()-last>60: pickle.dump(D,open(f+'.tmp','wb')); os.replace(f+'.tmp',f); last=time.time(); print(len(D),'pictures',nm,'asteroids %.0f s'%(time.time()-t),'errors',bad,flush=True)
pickle.dump(D,open(f+'.tmp','wb')); os.replace(f+'.tmp',f); print('DONE',len(D),nm,'%.0f s'%(time.time()-t),'errors',bad,flush=True)
