"""Direction and strength of one-sided light on each night, with errors from random positions. usage: angle.py N FROM TO"""
from wedge import *
def run(n,a,b,rin=2.2,rout=7.):
    G=collections.defaultdict(list); out=[]
    for x in sorted(images(n),key=lambda x:x['date']):
        if a<=x['date']<b: G[x['date'][:10]].append(x)
    for d,D in G.items():
        z=nightset(n,D,0.)
        if z is None: continue
        w,s,T,M,x=z; b0=np.median(T[(rr>10)&(rr<18)]); S=T-b0; sd=1.4826*np.median(abs(S[(rr>8)]-np.median(S[(rr>8)]))); core=S[rr<=2.5].sum(); pas=np.arange(0,360,15); E=np.linalg.solve(M,[1,0]); N=np.linalg.solve(M,[0,1]); E/=np.hypot(*E); N/=np.hypot(*N); th=np.degrees(np.arctan2(xx*E[0]+yy*E[1],xx*N[0]+yy*N[1]))%360; ring=(rr>rin)&(rr<=rout); f=[]
        for p in pas: m=ring&(abs((th-p+180)%360-180)<=22.5); f.append(S[m].sum())
        f=np.array(f); m=ring&(abs((th-pas[f.argmax()]+180)%360-180)<=22.5); e=sd*np.sqrt(m.sum()); med=np.median(f); u=S*ring*(abs((th-pas[f.argmax()]+180)%360-180)<=40); ang=np.degrees(np.arctan2((u*np.sin(np.radians(th))).sum(),(u*np.cos(np.radians(th))).sum()))%360
        print(d,'V %.1f core %.0f'%(x['vmag'],core),'| strongest direction %3.0f (refined %3.0f): %.2f of its light, %.1f sigma above the middle direction; second (90+ away) %.1f sigma'%(pas[f.argmax()],ang,(f.max()-med)/core,(f.max()-med)/e,(f[abs((pas-pas[f.argmax()]+180)%360-180)>=90].max()-med)/e),'|',' '.join('%d:%.1f'%(p,(q-med)/e) for p,q in zip(pas[::2],f[::2])),flush=True); out.append((d,pas,f,e,core,ang))
    return out
if __name__=='__main__': run(int(sys.argv[1]),sys.argv[2],sys.argv[3])
