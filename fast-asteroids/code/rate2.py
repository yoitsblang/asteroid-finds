"""Rate of fast spinners again, with the TESS verdicts. A listed spinner counts 1 if TESS confirms it, 0 if TESS shows a slower or other spin; one without an answer counts with the share confirmed in its grade. Interval by drawing that share (beta) and the count (gamma)."""
import csv,numpy as np,collections
P='C:/Users/HP-Omen/Documents/Sky Hunt/release/fast-asteroids/'; R=[r for r in csv.DictReader(open(P+'fast_spinners.csv',encoding='utf8'))]
key=[k for k in R[0]]; H=[k for k in key if k.lower() in ('h','abs_mag','h_mag')][0]; sw=[k for k in key if 'swing' in k.lower()][0]; aa=[k for k in key if k in ('a_au','a','distance_au')][0]
F=lambda r,k:float(r[k]); S=[r for r in R if r['grade'] in ('secure','likely, exact spin unsure') and F(r,sw)>=.3 and 14<F(r,H)<=18]
good={'confirmed','seen, weak'}; bad={'three bumps per turn','four bumps per turn','half wave stronger: slower spin','another period is stronger'}
G={}
for g in ('secure','likely, exact spin unsure'):
    c=sum(r['tess_result'] in good for r in R if r["grade"]==g and F(r,sw)>=.3); b=sum(r['tess_result'] in bad for r in R if r["grade"]==g and F(r,sw)>=.3); G[g]=(c,b); print(g,'right',c,'wrong',b)
OLD={'whole belt':[(2,4.6),(7,9.4),(25,31.9),(32,95.9)],'inner belt':[(2,26.5),(5,37.8),(13,83.6),(21,124.9)]}; rng=np.random.default_rng(1); OUT={}
for nm,lim in (('whole belt',9),('inner belt',2.5)):
    for i in range(4):
        X=[r for r in S if 14+i<F(r,H)<=15+i and F(r,aa)<lim]; n0,r0=OLD[nm][i]; ok={g:sum(r['grade']==g and r['tess_result'] in good for r in X) for g in G}; un={g:sum(r['grade']==g and r['tess_result'] not in good|bad for r in X) for g in G}
        ex=sum(ok[g]+un[g]*(G[g][0]+.5)/(sum(G[g])+1) for g in G); D=[]
        for _ in range(20000):
            n=sum(ok[g]+rng.binomial(un[g],rng.beta(G[g][0]+.5,G[g][1]+.5)) for g in G); D.append(rng.gamma(n+.5))
        k=r0/n0; lo,hi=np.percentile(D,[2.5,97.5]); OUT[nm,i]=(len(X),ex,ex*k,lo*k,hi*k); print(nm,'H %d-%d'%(14+i,15+i),'listed',len(X),'(old count %d)'%n0,'TESS yes',ok,'no answer',un,'-> %.1f real; rate %.1f per 100,000 (%.1f to %.1f), was %.1f'%(ex,ex*k,lo*k,hi*k,r0))
