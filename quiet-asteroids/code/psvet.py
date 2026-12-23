"""Third vetting step for flags: Pan-STARRS sources (all, also faint) near every reading of a flagged asteroid. Readings with an explanation are dropped, the rule is applied again."""
import pickle,json,os,csv,io,time,urllib.request,numpy as np,concurrent.futures as cf; from fast import load
EX=load(); R=pickle.load(open('F:/AsteroidPairs/data/orb.pkl','rb')); Z=np.load('meas/wscore.npz'); T,r,z,se=Z['T'],Z['r'],Z['z'],Z['se']; FL=pickle.load(open('meas/flags.pkl','rb'))[1]; CF='meas/psvet.json'; C=json.load(open(CF)) if os.path.exists(CF) else {}
def ask(j):
    k='%.5f_%.5f'%(T[j,8],T[j,9])
    if k in C: return
    if T[j,9]<-30.5: C[k]=None; return
    u=f"https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/stack.csv?ra={T[j,8]:.5f}&dec={T[j,9]:.5f}&radius={40/3600:.5f}&columns=[raMean,decMean,nDetections,gPSFMag,rPSFMag,iPSFMag,zPSFMag,rKronMag,primaryDetection]&pagesize=500"
    for t in range(4):
        try: C[k]=[[float(q[c] or -999) for c in ('raMean','decMean','nDetections','gPSFMag','rPSFMag','iPSFMag','zPSFMag','rKronMag')] for q in csv.DictReader(io.StringIO(urllib.request.urlopen(u,timeout=60).read().decode()))]; return
        except Exception as x: time.sleep(3+2*t)
J=[j for f in FL for j in f[4] if z[j]>1]
with cf.ThreadPoolExecutor(2) as p: list(p.map(ask,J))
json.dump(C,open(CF,'w'))
def why(j):
    L=C.get('%.5f_%.5f'%(T[j,8],T[j,9])); o=[]
    if L is None: return 'no map'
    for q in L:
        e=np.hypot((q[0]-T[j,8])*np.cos(np.radians(T[j,9])),q[1]-T[j,9])*3600; m=min([x for x in q[3:8] if 5<x<40] or [99]); d=m-T[j,6]
        if (e<7 and d<4.5) or (e<9.5 and d<2.5) or .16*10**(-.4*(d+6.))*(9/max(e,3))**2.5*(3 if e<12 else 1)>.015: o.append((round(e,1),round(m,1)))
    return sorted(set(o))[:3]
left=0
for a,m,q,pl,I in sorted(FL,key=lambda f:-f[2]):
    W={j:(why(j) if z[j]>1 else []) for j in I}; K=[j for j in I if not W[j]]; w=1/se[K]**2; m2=(w*r[K]).sum()/w.sum() if K else 0; q2=m2*np.sqrt(w.sum()) if K else 0; hi=[j for j in K if z[j]>2]; ok=q2>4 and len(hi)>=1; left+=ok
    print('%s%-22s'%('** ' if ok else '   ',R[a][0][:22]),'left %+.1f%% (%.1f)'%(92.1*m2,q2),[('%s %s'%(EX[int(T[j,0])]['exposure'][4:17],EX[int(T[j,0])]['filter']),'%+.1f(%.1f)'%(92.1*r[j],z[j]),W[j]) for j in I if z[j]>1])
print('left',left)
