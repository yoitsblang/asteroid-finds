from lc import *
o=np.load('jit.npy'); J={int(k):v for k,v in json.load(open('johnston.json')).items()}; n=o[:,0].astype(int); N,D,G,a=o[:,1],o[:,3],o[:,4],o[:,5]; c=o[:,2]/(N-7); belt=(a>1.7)&(a<4.2)&(D<20)&(D>2); coh=o[:,10]/np.maximum(o[:,11],1e-9)
fl=np.array([LC[k]['bin'] if k in LC else '' for k in n]); kn=np.isin(n,list(J))|(fl=='B')|(fl=='M')|(fl=='?')
def per(k):
    try: return float(re.sub('[<>]','',LC[k]['P'])) if LC[k]['U'][:1] in('2','3') else np.nan
    except Exception: return np.nan
P=np.array([per(k) if k in LC else np.nan for k in n]); f=(P>2.1)&(P<4.); ok=belt&np.isfinite(P)
kd=ok&kn&(c>1.8)&(G<18.5); F1=f[kd].mean(); print('fast share of known jittery doubles %.2f (%d)'%(F1,kd.sum()))
for lo,hi in ((14,17),(17,18),(18,19),(19,20)):
    q=ok&~kn&(G>=lo)&(G<hi); base=f[q&(c<1.2)].mean(); print('G %d-%d quiet %.3f (%d) |'%(lo,hi,base,(q&(c<1.2)).sum()),' | '.join('%.1f-%.1f: fast %d of %d, doubles %.0f+-%.0f%%'%(x,y,(q&f&(c>=x)&(c<y)).sum(),(q&(c>=x)&(c<y)).sum(),100*(f[q&(c>=x)&(c<y)].mean()-base)/(F1-base),100*np.sqrt(f[q&(c>=x)&(c<y)].mean()*(1-f[q&(c>=x)&(c<y)].mean())/max(1,(q&(c>=x)&(c<y)).sum()))/(F1-base)) for x,y in ((1.2,1.5),(1.5,2),(2,2.5),(2.5,3.5),(3.5,5),(5,99))))
q=ok&~kn&(G<18.5)&(c>2.5)
for nm,s in (('neighbours agree over .4',coh>.4),('0-.4',(coh>0)&(coh<=.4)),('under 0',coh<=0)): x=q&s; print(nm,'fast %d of %d = %.0f%%'%((x&f).sum(),x.sum(),100*f[x].mean()))
w=(a>1.7)&(a<4.2)&(D<20)&~kn; print('all unlisted with jitter over 2.5: G<18.2: %d, G<19: %d, G<20: %d'%tuple((w&(c>2.5)&(G<g)).sum() for g in (18.2,19,20)))
fs=belt&f&(G<17.5); print('of all fast spinners (2.1-4 h), G<17.5: %d, jitter over 1.8: %d (%.0f%%), known doubles %d'%(fs.sum(),(fs&(c>1.8)).sum(),100*(c[fs]>1.8).mean(),(fs&kn).sum())); ss=belt&(P>5)&(P<30)&(G<17.5); print('of spins 5-30 h: %d, jitter over 1.8: %d (%.0f%%)'%(ss.sum(),(ss&(c>1.8)).sum(),100*(c[ss]>1.8).mean()))
