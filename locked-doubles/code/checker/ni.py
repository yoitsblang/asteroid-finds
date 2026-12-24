"""does one night carry the gain of the losses? per night chi2 difference, and refits without the strongest nights"""
from gn import *; exec(open('eq.py').read().split('def run')[0].split('from gn import *')[1])
for n,m in ((6916,19667),(16941,23621)):
    sp,h,D,Z,ed=setup(n,m); Bz=blocks(D,Z); wl=lambda B,l:[(b[0],b[1]-q,b[2],b[3]) for b,q in zip(B,l)]; p=pickle.load(open(f'eq_{n}_{m}_4.pkl','rb'))[0]; l=loss(p,[b[0] for b in Bz],36); a,b=fit(Bz),fit(wl(Bz,l)); d=a[3][3]**2-b[3][3]**2; E=-1.0857*l[3]; ng=Z['z']['ngt']; u=np.unique(ng[ed]); v=np.array([d[ng==q].sum() for q in u]); o=np.argsort(-v); i=E>.05
    print(n,'gain in ZTF %.0f, edge-on season %.0f, points with loss>.05: %d on %d nights, their gain %.0f'%(d.sum(),d[ed].sum(),i.sum(),len(set(ng[i])),d[i].sum()),'| best nights',[(int(u[k]),round(float(v[k]),1)) for k in o[:7]],'worst',[(int(u[k]),round(float(v[k]),1)) for k in o[-3:]],'nights better/worse in loss',int(sum(d[ng==q].sum()>0 for q in set(ng[i]))),int(sum(d[ng==q].sum()<0 for q in set(ng[i]))))
    for cut in (1,2,3,5):
        k=~np.isin(ng,u[o[:cut]]); Zc={q:(w[k] if isinstance(w,np.ndarray) and len(w)==len(ng) else w) for q,w in Z.items()}; B2=blocks(D,Zc); l2=l[:3]+[l[3][k]]; x,y=fit(B2)[2],fit(wl(B2,l2))[2]; print('   without the best %d nights: total gain %.0f (ZTF %.0f, TESS edge-on %.0f)'%(cut,sum(x)-sum(y),x[3]-y[3],x[0]-y[0]),flush=True)
