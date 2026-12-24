"""build.py PART OF: for every asteroid and model: spin check from Gaia's brightness, and the calculated light-centre shift per passage (ball part, swing part) for the true zero phase and 24 turned ones -> mod/PART.pkl"""
import sys,pickle,json,time,os,re; sys.path.insert(0,'F:/Lopside'); from lc import *; import glob
S,H,T=pickle.load(open('F:/Lopside/raw.pkl','rb')); import csv,io; A={int(r['id']):int(r['number']) for r in csv.DictReader(open('F:/Lopside/lit/asteroids.csv',encoding='utf-8-sig')) if r['number']}
def spin(b):
    q=[float(x) for x in b.split()]; o=dict(lam=q[0],bet=q[1],P=q[2],jd0=q[3],phi0=q[4]); o['c']=q[5] if len(q)>5 else .1; return o
def facets(h): nv,nf=int(h[0]),int(h[1]); v=h[2:2+3*nv].reshape(-1,3).astype(float); f=h[2+3*nv:2+3*nv+3*nf].reshape(-1,3).astype(int)-1; return v,f
Z=json.load(open('F:/Rulers/sizes.json'))['d']
def dia(k): v=Z.get(str(k)); return 0 if v is None else v[1] if v[1] else 1329/np.sqrt(.12)*10**(-(v[0] or 14.)/5)
if __name__=='__main__':
    part,of=int(sys.argv[1]),int(sys.argv[2]); os.makedirs('F:/Lopside/mod',exist_ok=True); R=np.concatenate([np.load(f) for f in sorted(glob.glob('F:/Lopside/rows/*.npy'))]); n=R[:,0].astype(int); o=np.argsort(n,kind='stable'); R,n=R[o],n[o]; U,i0=np.unique(n,return_index=True); i1=np.r_[i0[1:],len(n)]; by={}
    for (a,m) in S:
        if a in A and (a,m) in H: by.setdefault(A[a],[]).append((a,m))
    out={}; t0=time.time(); bad={}
    for k,(u,p,q) in enumerate(zip(U,i0,i1)):
        if k%of!=part or u not in by: continue
        r=R[p:q]; _,ix=np.unique(np.round(r[:,1],4),return_index=True); r=r[ix]; res=[]
        for am in by[u]:
            try:
                s=spin(S[am]); g=shape(facets(H[am])); M=frame(s['lam'],s['bet']); a=angle(s,r[:,1],r[:,24]); SS,EE=r[:,18:21],r[:,21:24]; K=24; I=np.zeros((K,len(r))); X=np.zeros((K,len(r),3))
                for j in range(K): b=a+2*np.pi*j/K; I[j],x=light(*g,turn(M,b,SS),turn(M,b,EE),.1); X[j]=back(M,b,x)
                al=np.einsum('kni,ni->kn',X,r[:,15:18]); res.append(dict(model=am[1],spin=s,I=I,al=al,X0=X[0],B=np.stack([back(M,a,np.tile(e,(len(r),1))) for e in np.eye(3)],2),nf=len(g[0])))
            except Exception as e: bad[repr(e)[:60]]=bad.get(repr(e)[:60],0)+1
        if res: out[int(u)]=dict(r=r,D=dia(u),m=res)
        if k%200==part: print(k,len(U),len(out),bad,'%.0f s'%(time.time()-t0),flush=True)
    pickle.dump(out,open(f'F:/Lopside/mod/{part}.pkl','wb'),4); print('DONE',len(out),bad,'%.0f s'%(time.time()-t0))
