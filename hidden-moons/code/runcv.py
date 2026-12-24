from cv import *
import csv
fn=sys.argv[1:]; d={}
for f in fn: d.update(json.load(open(f)))
J=json.load(open('johnston.json')); C=[]
for k,v in d.items():
    L=v['L']
    if len(L)<2: continue
    left=(v['c0']-L[0][0])/(v['N']-12); gap=(L[0][0]-L[1][0])/max(left,1)
    if gap>6: C.append((gap,int(k),left,L[0],v))
C.sort(reverse=True); W={c[1] for c in C}; R={}
for f in sorted(glob.glob('rows/*.npy')):
    X=np.load(f); n=X[:,0].astype(int)
    for k in W&set(np.unique(n).tolist()): R.setdefault(k,X[n==k])
out=[]
for gap,k,left,b,v in C:
    q=[cv(R[k],v['D'],b[1],seed=s) for s in (0,1)]; m=q[0][0]; e0=np.mean([x[1] for x in q]); e1=np.mean([x[2] for x in q]); out.append(dict(n=k,D=v['D'],G=v['G'],N=v['N'],jit=v['c0']/(v['N']-7),left=left,gap=gap,P=b[1],R=b[2],dR=b[3]*b[2],rel=b[4],pole=b[5],e0=e0,e1=e1,known=str(k) in J)); json.dump(out,open(fn[0].split('_')[0]+'_cv.json','w'))
    print('%6d%s D %.1f G %.1f N %d jitter %.1f left %.2f gap %.0f P %.4f R %.2f+-%.2f (%.2f) | left-out visits: no moon %.2f, moon %.2f -> %s'%(k,'*' if str(k) in J else ' ',v['D'],v['G'],v['N'],v['c0']/(v['N']-7),left,gap,b[1],b[2],b[3]*b[2],b[4],e0,e1,'GOOD' if e1<.6*e0 else 'weak'),flush=True)
