"""Version two, real masses, opened once. Checks of RULES.md in order: Dawn, JPL list, Gaia against ground telescopes, halves, witnesses."""
import numpy as np,json,re,sys; from solve2 import *
Q=load(); print(len(Q),'small asteroids'); J={}
for l in open('t6.txt',encoding='utf8'):
    m=re.match(r'^\s{0,3}(\d{1,4})\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s',l)
    if m and len(l)>40: J.setdefault(int(m[1]),(float(m[2]),float(m[3]),float(m[4])))
pr=GN+.002; Z={}
def go(use,sel=None):
    m,s,M,b,R,C=glob_(Q,use,sel); sf=1/np.sqrt(np.maximum(1/s**2-1/pr**2,1e-30)); mf=m*sf**2/s**2; g=(np.arange(N)>=NP)&(1-(s/pr)**2>.2); w=max(1.,np.sqrt(np.mean((mf[g]/sf[g])**2))); return dict(v=G0+mf[:NP],s=sf[:NP]*w,w=w,R=R,M=np.diag(M).copy(),gh=mf[NP:]/sf[NP:]/w,g=g[NP:])
for u in ('gaia','ground','both','all'):
    q=Z[u]=go(u); v,s=q['v'],q['s']; r=v/s; print('==',u,'ghost factor %.2f, ghosts over 4 errors %d'%(q['w'],(abs(q['gh'][q['g']])>4).sum()),'| over 3/5/10 errors:',[(r>k).sum() for k in (3,5,10)],'negative beyond 3:',(r<-3).sum())
    for n,d in ((1,62.62838),(4,17.288245)): k=list(PN).index(n); print('  ',n,'%.4f +- %.4f Dawn %.4f: %+.1f errors, %+.2f%%'%(v[k],s[k],d,(v[k]-d)/s[k],100*(v[k]/d-1)))
    ix=[k for k in range(NP) if PN[k] in J and r[k]>5 and J[PN[k]][2]>3]; p=np.array([(v[k]-J[PN[k]][0])/np.hypot(s[k],J[PN[k]][1]) for k in ix]); print('   in common with JPL (mine over 5):',len(ix),'difference in joint errors: mean %.2f scatter %.2f, over 3: %d'%(p.mean(),p.std(),(abs(p)>3).sum()),[(int(PN[k]),round(float(q_),1)) for k,q_ in zip(ix,p) if abs(q_)>3])
a,b=Z['gaia'],Z['ground']; w=(a['v']/a['s']>3)&(b['v']/b['s']>3); p=(a['v']-b['v'])[w]/np.hypot(a['s'],b['s'])[w]; print('Gaia alone against telescopes on the ground alone, both over 3 errors:',w.sum(),'masses, difference mean %.2f scatter %.2f, over 3: %d'%(p.mean(),p.std(),(abs(p)>3).sum()))
E,O=go('all',lambda n:n%2==0),go('all',lambda n:n%2==1); w=(E['v']/E['s']>3)&(O['v']/O['s']>3); p=(E['v']-O['v'])[w]/np.hypot(E['s'],O['s'])[w]; print('even against odd small asteroids:',w.sum(),'masses, mean %.2f scatter %.2f, over 3: %d'%(p.mean(),p.std(),(abs(p)>3).sum()))
q=Z['all']; W={k:[] for k in range(NP)}
for n,(jm,A,c,*st) in q['R'].items():
    for i,j in enumerate(jm):
        if j<NP: W[j].append((A[i,i]/q['M'][j],n))
L=[]
for k in range(NP):
    v,s=q['v'][k],q['s'][k]
    if v/s<4: continue
    t=sorted(W[k],reverse=True)[:5]; L.append(dict(n=int(PN[k]),gm=float(v),err=float(s),gaia=[float(Z['gaia']['v'][k]),float(Z['gaia']['s'][k])],ground=[float(Z['ground']['v'][k]),float(Z['ground']['s'][k])],jpl=J.get(int(PN[k])),wit=[(int(n),round(float(x),2)) for x,n in t],top=float(t[0][0])))
json.dump(L,open('final_list.json','w')); two=[x for x in L if x['top']<.9]; print(len(L),'masses over 4 errors, with two witnesses:',len(two),'; over 5:',sum(x['gm']/x['err']>5 for x in two)); new=[x for x in two if x['gm']/x['err']>5 and (x['jpl'] is None or x['jpl'][2]<3)]; print('not in the JPL list over 5 errors with two witnesses:',len(new),[(x['n'],'%.4f'%x['gm'],'%.1f'%(x['gm']/x['err'])) for x in sorted(new,key=lambda x:-x['gm']/x['err'])]); one=[x for x in L if x['top']>=.9 and x['gm']/x['err']>5]; print('single witness:',[(x['n'],'%.4f'%x['gm'],'%.1f'%(x['gm']/x['err'])) for x in one])
sh=[x for x in two if x['jpl'] and x['err']<x['jpl'][1]/1.5]; print('1.5 times sharper than JPL:',len(sh)); np.savez('open2.npz',pn=PN,g0=G0,**{f'{u}_{c}':Z[u][c] for u in Z for c in 'vs'})
