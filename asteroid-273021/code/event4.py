"""Lasting brightenings, softer bar, judged against each asteroid's own normal wobble."""
import numpy as np,glob,sys,warnings; warnings.filterwarnings('ignore'); from event2 import day
R=np.concatenate([np.load(f) for f in sorted(glob.glob('out3/c*.npy'))]); R=R[np.lexsort((R['t'],R['n']))]
# note: only blocks beyond 0.12 are stored, so an asteroid's wobble is the rms of its stored blocks outside the event over its number of blocks seen
def ev(sg,dmin,agree,gap=75):
    g=(sg*R['d']>dmin)&(sg*R['d']/R['e']>3)&(np.where(sg>0,R['lo'],-R['hi'])>agree); Q=R[g]; out=[]; i=0
    while i<len(Q):
        j=i+1
        while j<len(Q) and Q['n'][j]==Q['n'][i] and Q['t'][j]-Q['t'][j-1]<gap: j+=1
        out.append((i,j)); i=j
    return Q,out
i0=np.searchsorted(R['n'],np.arange(0,900001)) 
def table(sg,dmin=.15,agree=.1):
    Q,E=ev(sg,dmin,agree); T=[]
    for i,j in E:
        if j-i<2 or Q['nf'][i:j].max()<2: continue
        q=Q[i:j]; n=int(q['n'][0]); a=R[i0[n]:i0[n+1]]; o=a[(a['t']<q['t'][0]-1)|(a['t']>q['t'][-1]+1)]; w=1/(q['e']**2+.05**2); D=abs(np.average(q['d'],weights=w)); same=o[sg*o['d']>.15]; wob=np.sqrt((o['d']**2).sum()/max(8,len(o)))
        T.append((D/np.hypot(np.sqrt(1/w.sum()),max(wob,.06)),D,j-i,n,len(o),len(same),wob,i,j))
    return Q,sorted(T,reverse=True)
if __name__=='__main__':
    QB,B=table(-1.); QF,F=table(1.); print('files',len(glob.glob('out3/c*.npy')),'bright',len(B),'faint',len(F))
    for s in (2,2.5,3,3.5,4,5): print('  score>=%.1f: bright %d faint %d | with 3+ blocks: %d %d'%(s,sum(x[0]>=s for x in B),sum(x[0]>=s for x in F),sum(x[0]>=s and x[2]>=3 for x in B),sum(x[0]>=s and x[2]>=3 for x in F)))
    for x in B[:int(sys.argv[1])]:
        q=QB[x[7]:x[8]]; y=q[0]; print('%-7d score %.1f dev %.2f wob %.2f others %d same way %d | H %.1f a %.2f e %.2f q %.2f scat %.2f | '%(x[3],x[0],x[1],x[6],x[4],x[5],y['H'],y['a'],y['ecc'],y['a']*(1-y['ecc']),y['scat'])+' '.join('%s %+.2f(%df %dn %dp r%.2f al%.0f V%.1f)'%(day(z['t']),z['d'],z['nf'],z['nn'],z['no'],z['r'],z['al'],z['pre']) for z in q))
