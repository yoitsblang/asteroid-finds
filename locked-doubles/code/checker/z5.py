"""joint fits. python z5.py N MODEL what TL"""
import z3; from z3 import *
n,m,what,TL=int(sys.argv[1]),int(sys.argv[2]),sys.argv[3],float(sys.argv[4]); _,edge,obl=CASES[n]; sp,h,D=sets(n,m,edge,obl); Z=zset(n,m); Z['em']=np.hypot(.65*Z['z']['sigmapsf'],.025); Z['P']=np.linalg.pinv(Z['X']/Z['em'][:,None]); ok=np.ones(len(Z['mag'])); se=Z['z']['sea']; es=0 if n==16941 else 2; ed=se==es; N=[len(d['y']) for d in D]
src=f'F:/Lopside/referee/tess/{"pf_6916_19668_m" if m==19668 else MOD[n][1]}.pkl'; F=pickle.load(open(src,'rb')); z1=pickle.load(open(f'z1_{n}.pkl','rb')); E=z1[1]; inn=E>.1
def show(nm,c,cz,r,extra=''):
    q=(r/Z['em'])**2; print(f'{n}/{m} {nm:16s} TESS edge {c[0]:.0f}/{N[0]} oblique {c[1]:.0f}/{N[1]} Gaia {c[2]:.0f}/{N[2]} ZTF {cz:.0f}/{len(r)} (edge-on season {q[ed].sum():.0f}/{ed.sum()}, the {inn.sum()} loss points {q[inn].sum():.0f}, mean left {r[inn].mean():+.3f}, others {r[ed&~inn].mean():+.3f}) TOTAL {sum(c)+cz:.0f} {extra}',flush=True)
if what=='convex':
    c,cz,r,x,G,H=convexz(D,Z,ok,TL=TL); show('free convex',c,cz,r); np.savez(f'cx_{n}_{m}.npz',x=x,G=G,r=r,e0=D[0]['cx'])
else:
    g=None if what=='sep' else float(what); X0=[q[1].copy() for q in F if (q[0]<0 or q[0]>=2 if g is None else q[0]==g)]
    if g is not None: X0+= [q[1].copy() for q in F if q[0] in (.8,1.,1.2) and q[0]!=g]
    if g is None:
        for q in X0: q[1]=q[1] if q[1]>1.5 else 2.
    f,p=pairrun(D,Z,ok,X0,g,TL); c,_,cz,r,xx=chiz(p,D,Z,ok,30,g,True); q=p.copy(); q[1]=g or p[1]; _,(a,Ce,A,B,C)=PF.light(q,D,6,None); show('pair g=%.2f'%q[1],c,cz,r,'k %.2f a %.2f gap %.2f b/a,c/b %.2f %.2f %.2f %.2f tilt %.0f %.0f'%(p[0],a,a-A[0]-A[1],*p[2:6],*p[7:])); pickle.dump((q,c,cz,r),open(f'pz_{n}_{m}_{what}.pkl','wb'))
