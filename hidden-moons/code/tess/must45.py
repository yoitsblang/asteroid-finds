import sys; sys.argv=['x']
from geo import *
from ecl import prep,despin,LC,sp
import re,pickle,glob
F={z['number']:z for z in json.load(open('F:/Moons/final.json')) if z['cls']=='A'}; eps=np.radians(23.4392911); M=np.array([[1,0,0],[0,np.cos(eps),-np.sin(eps)],[0,np.sin(eps),np.cos(eps)]]); rows=[]; C=json.load(open('tilt.json')) if os.path.exists('tilt.json') else {}
for f in sorted(glob.glob('lc/*.pkl')):
    k=os.path.basename(f)[:-4]; n=int(k.split('_')[0])
    if n not in F: continue
    L=pickle.load(open(f,'rb')); q=prep(L) if L is not None else None
    if q is None or np.ptp(q[0])<4: continue
    z=F[n]; t,y,w=q
    if k not in C:
        S=vec(n,'500@10',t[0],t[-1]+.5,'1d'); E=vec(n,'500@-95',t[0],t[-1]+.5,'1d'); lo,la=np.radians(z['lon']),np.radians(z['lat']); p=M@np.array([np.cos(la)*np.cos(lo),np.cos(la)*np.sin(lo),np.sin(la)]); C[k]=[[float(np.degrees(np.arcsin(-(X[i,1:]@p)/np.linalg.norm(X[i,1:])))) for i in (0,-1)] for X in (S,E)]; json.dump(C,open('tilt.json','w'))
    (s0,s1),(e0,e1)=C[k]; kk=z['k1'] if z['k1'] and np.isfinite(z['k1']) else .4; D1=z['D']/np.sqrt(1+kk*kk); lim=np.degrees(np.arcsin(min(1,.5*D1*(1+kk)*1.1/z['a']))); m=lambda a,b:0. if a*b<0 else min(abs(a),abs(b)); ti=min(m(s0,s1),m(e0,e1)); T=np.ptp(t); dep=kk**2/(1+kk**2); h=None
    try: h=float(LC[n]['P'])
    except Exception: h=sp.get(n)
    if h and h<16: c,fb,e,x=despin(t,y,w,24/h+np.linspace(-1.5/T,1.5/T,31),step=2.)
    else: c,fb,e,x=despin(t,y,w,[1.],nh=0,step=2.)
    s2=np.median((e*np.sqrt(w))**2)/.4549; w=w/s2; g=abs(e)*np.sqrt(w)<4.5; t,e,w=t[g],e[g],w[g]; dur=z['D']/(2*np.pi*z['a']/z['P']); 
    def one(P):
        m=max(6,int(np.ceil(3*P/dur))); m+=m%2; b=np.minimum(((t/P)%1*m).astype(int),m-1); A,B=np.bincount(b,w*e,m),np.bincount(b,w,m); A,B=A+np.roll(A,1)+np.roll(A,-1),B+np.roll(B,1)+np.roll(B,-1); A2,B2=A+np.roll(A,m//2),B+np.roll(B,m//2); full=(B>0)&(np.roll(B,m//2)>0); o=np.where(full,-A2/np.sqrt(np.maximum(B2,1e-9)),-9); j=o.argmax(); return o[j],-A2[j]/max(B2[j],1e-9),1/np.sqrt(max(B2[j],1e-9))
    two=lambda P: max((one(P*(1+u*P/T)) for u in np.linspace(-.15,.15,7)),key=lambda r:r[0])
    own=two(z['P']); rng=np.random.default_rng(1); PR=[p for p in z['P']*rng.uniform(.6,1.6,900) if abs(1/p-1/z['P'])>1.5/T][:400]; R=np.array([two(p)[0] for p in PR]); 
    if len(R)<100: continue
    cl='MUST' if ti<.5*lim else 'cannot' if ti>lim+2*z['dpole'] else 'maybe'; rows.append((cl,n,k,ti,lim,z['dpole'],100*dep,100*own[1],100*own[2],own[0],1+(R>=own[0]).sum(),R.max()))
for x in sorted(rows,key=lambda r:(r[0]!='MUST',r[0],r[1])): print('%-6s %6d %-16s tilt %4.1f limit %4.1f (pole +-%.0f) expected up to %.1f%% | deepest %.1f+-%.1f%%, %.1f sigma, rank %d of 400 (greatest %.1f)'%x)

for c in ('MUST','maybe','cannot'):
    r=np.array([x[10]/401 for x in rows if x[0]==c]); print(c,len(r),'curves; mean share of periods at least as good %.2f (chance 0.50); under 0.05: %d, expected %.1f; fisher sum %.1f (chance %.0f)'%(r.mean(),(r<.05).sum(),.05*len(r),-2*np.log(r).sum(),2*len(r)))
import collections
for c in ('MUST','maybe','cannot'):
    by=collections.defaultdict(list); [by[x[1]].append(x[10]/401) for x in rows if x[0]==c]; kn=[k for k in by if F[k]['known']]; g=lambda K: 'asteroids %d: geometric mean share per asteroid '%len(K)+', '.join('%d: %.3f'%(k,np.exp(np.mean(np.log(by[k])))) for k in sorted(K,key=lambda k:np.mean(np.log(by[k]))))
    print(c,'KNOWN',g(kn)); print(c,'NEW',g([k for k in by if k not in kn]))
