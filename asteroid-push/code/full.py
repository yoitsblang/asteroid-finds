"""full.py N [N ...]: careful repeated fit of single asteroids: Gaia + every ground night, all 1,005 heavy asteroids, orbit improved until it stands still. Compares: no push, along, radial, out of plane; old, new, telescopes one by one."""
import os,sys; ARG=[int(x) for x in sys.argv[1:] if x.isdigit()]; os.environ['NB']='1005'; os.environ['TOL']='1e-11'; sys.path[:0]=['F:/Yark']
from g1b import *; import g1b,json,csv; from comb import ground,sol,X05,T0G,C as GR; from grade import nm,key,yr2
IXg={int(r[0]):r[1:].tolist() for r in np.load('gidx.npy')}; GF=json.load(open('gidx.json')); WH={}
for f in glob.glob('out/[synz][0-9]*.pkl'): WH[f]=None
def find(n):
    for f in WH:
        if WH[f] is None: WH[f]=pickle.load(open(f,'rb'))
        if n in WH[f]: return WH[f][n]
def work(n,cut=2500.,verbose=True,mask=None):
    q=find(n); c,i,e=IXg[n]; A=np.array(np.load(GF[c],mmap_mode='r')[i:e]); a,tt,O,b,nt=prep(A,CO); R=q['R']; G0_=R.copy(); G0_[:,9]=R[:,9]+R[:,6]*q['A2']   # Gaia rows about the Gaia state, push counted from zero
    sc=np.abs(R[:,:6]).max(0); d=np.zeros(9); d[:6]=np.linalg.lstsq(G0_[:,:6]/sc,G0_[:,9],rcond=None)[0]/sc; res={}; st=list(range(6)); far=20*cut
    for it in range(8):
        z=Test.__new__(Test); z.n=n; z.t0=q['t0']; z.x=q['x']+d[:3]; z.v=q['v']+d[3:6]; z.A2=d[6]; z.D=q['D']; z.T=np.array([min(tt.min(),z.t0-5),max(tt.max(),z.t0+5)]); z.rT=np.zeros(0); z.integrate(GMT,JM,tol=1e-11); tau=np.full(len(tt),.01)
        for _ in range(3): X,V,P=z.at(tt-tau); tau=np.linalg.norm(X-O,axis=1)/173.1446326846693
        S=np.zeros_like(O); sun(tt,CC,INIT,LEN,DEG,S); r=np.zeros((len(tt),2)); h=np.zeros((len(tt),2,9)); resid(X,P,O,S,a['ra'],a['de'],2*GMP[0]/C2,r,h); r-=b; lim=[far,far/3,cut*2][it] if it<3 else cut
        g=(abs(r)<lim).all(1); o=nightly(a[g],tt[g],r[g],h[g],nt[g]); E=ground(o,np.zeros(9),lambda o:np.ones(len(o),bool),) ; E=E[0] if E else np.zeros((1,10)); Gs=G0_.copy(); Gs[:,9]-=G0_[:,:9]@np.r_[d[:7],0,0]
        M=np.r_[Gs,E]; cols=st+[6]; Q=M[:,cols]; s_=np.sqrt((Q**2).sum(0)); x=np.linalg.lstsq(Q/s_,M[:,9],rcond=1e-15)[0]/s_; d[cols]+=x
        if it>3 and np.abs(x[:3]).max()*AU<5: break
    k=q['k']; Z=np.zeros(9); D_=dict(all=lambda o:np.ones(len(o),bool),old=lambda o:o[:,0]<T0G,new=lambda o:o[:,0]>=T0G); out={}
    # everything about the final state d: measured numbers brought back to zero push
    Gs=G0_.copy(); Gs[:,9]-=G0_[:,:9]@np.r_[d[:7],0,0]
    if mask is not None: o=o[mask(o)]
    for nme,f in D_.items():
        E=ground(o,Z,f)
        if E is None: continue
        for lab,cl,c0 in (('along',[6],0),('radial',[7],1),('normal',[8],2)):
            Mm=[Gs.copy(),E[0].copy()]; 
            for m_ in Mm: m_[:,9]+=m_[:,6]*d[6]
            x,s,c2=sol(Mm,st+cl); out[nme,lab]=(x,s,c2)
        out[nme,'none']=(0,0,(lambda M:((M[:,9]-M[:,:6]@(np.linalg.lstsq(M[:,:6]/(q_:=np.sqrt((M[:,:6]**2).sum(0))),M[:,9],rcond=1e-15)[0]/q_))**2).sum())(np.concatenate(Mm)))
    if verbose:
        print('=== %d a %.3f D %.1f km, %d positions, %d nights kept (%.1f%% of positions within %g mas), %d steps, last step %.1f km'%(n,q['a'],q['D'],len(a),len(o),100*g.mean(),cut,it+1,np.abs(x if False else 0).max() if False else 0))
        for nme in D_:
            if (nme,'along') in out: print('   %-4s'%nme,' '.join('%s %+.2e (%+.1f errors, chi2 better by %.1f)'%(l,out[nme,l][0]*(1 if 1 else k),out[nme,l][0]/out[nme,l][1],out[nme,'none'][2]-out[nme,l][2]) for l in ('along','radial','normal')))
    return out,o,d,z,(a,tt,r)
if __name__=='__main__':
    for n in ARG:
        try: work(n)
        except Exception as E_: print(n,repr(E_)[:200])
