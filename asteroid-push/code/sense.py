"""Are the spin senses of round asteroids less reliable? Side in the family against spin sense, by axis ratio. No astrometry used."""
import csv,numpy as np
R={int(r[0]):r for r in list(csv.reader(open('dr4spin.csv')))[1:]}; M=np.load('members_first.npy'); import glob
# all family members, also those without enough Gaia rows
N={}
for f in sorted(glob.glob('fam/families_2015/*.tab')):
    for l in open(f,errors='replace'):
        p=l.split()
        try: n=int(p[0]); a,e,s,H,x=map(float,p[1:6])
        except Exception: continue
        N.setdefault(n,(int(f.replace('\\','/').split('/')[-1][:3]),a,e,s,H,x))
L=np.array([(n,*N[n],float(R[n][1]),float(R[n][3]),float(R[n][5]) if R[n][5] else np.nan,float(R[n][11])) for n in N if n in R]); fam=L[:,1].astype(int); allf=np.array([v[0] for v in N.values()]); allx=np.array([v[5] for v in N.values()]); u,c=np.unique(allf[abs(allx)<=1],return_counts=True); big=u[c>=100]; x=L[:,6]; sg=np.sign(L[:,7]); ba=L[:,9]; H=L[:,5]; w=np.isin(fam,big)&(abs(x)>.3)&(abs(x)<1); print(len(L),'family members with a Gaia axis,',w.sum(),'used')
rng=np.random.default_rng(3)
def A(q,wt=None):
    y=np.sign(x[q])*sg[q]; wt=np.ones(q.sum()) if wt is None else wt; m=(wt*y).sum()/wt.sum(); return m,np.sqrt((wt**2*(y-m)**2).sum())/wt.sum()
B=((0,.55),(.55,.7),(.7,.85),(.85,1.01)); K2=((2.24,.29),(1.44,.34),(.78,.38),(.48,.48)); A0=None
hb=np.floor(H*2); ref=w&(ba<.55); hu,hc=np.unique(np.c_[fam[ref],hb[ref]],axis=0,return_counts=True); hd={tuple(k):v/ref.sum() for k,v in zip(hu,hc)}
for (l,h),(k,ke) in zip(B,K2):
    q=w&(ba>=l)&(ba<h); m,e=A(q); kk,cc=np.unique(np.c_[fam[q],hb[q]],axis=0,return_counts=True); own={tuple(a):b/q.sum() for a,b in zip(kk,cc)}; wt=np.array([min(hd.get((f,g),0)/own[(f,g)],10) for f,g in zip(fam[q],hb[q])]); m2,e2=A(q,wt); A0=A0 or (m,m2); print('b/a %.2f-%.2f  %6d members  agreement of side and sense %+.3f +- %.3f (share right %.1f%%), relative to the longest %.2f +- %.2f | same mix of families and brightness: %+.3f +- %.3f, relative %.2f | push relative %.2f +- %.2f'%(l,h,q.sum(),m,e,50+50*m,m/A0[0],e/A0[0],m2,e2,m2/A0[1],k/2.24,ke/2.24))
print('by brightness (all shapes):',[(round(l,1),'%.3f'%A(w&(H>=l)&(H<l+1))[0],int((w&(H>=l)&(H<l+1)).sum())) for l in (11,12,13,14,15,16)])
print('mean spin sense by shape: forward share',['%.2f-%.2f: %.1f%%'%(l,h,100*(sg[w&(ba>=l)&(ba<h)]>0).mean()) for l,h in B]); print('forward share on the inner / outer side',[('%.1f%%'%(100*(sg[w&(ba>=l)&(ba<h)&(x<0)]>0).mean()),'%.1f%%'%(100*(sg[w&(ba>=l)&(ba<h)&(x>0)]>0).mean())) for l,h in B])
