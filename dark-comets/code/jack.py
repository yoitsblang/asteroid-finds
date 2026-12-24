"""jack.py N ...: push with each telescope and each year left out in turn (Gaia + ground), biggest changes; and chi2 gain per telescope"""
import sys; MY=[int(x) for x in sys.argv[1:]]; sys.argv=['x']
from full import *
def name(c): c=int(c); return ''.join(chr((c>>s)&255) for s in (16,8,0))
for n in MY:
    out,o,d,z,_=work(n,verbose=False); q=find(n); R=q['R']; sc=np.abs(R[:,:6]).max(0); G0=R.copy(); G0[:,9]=R[:,9]+R[:,6]*q['A2']; Gs=G0.copy(); Gs[:,9]-=G0[:,:9]@np.r_[d[:7],0,0]; Gs[:,9]+=Gs[:,6]*d[6]
    def f(sel,gaia=True):
        E=ground(o,np.zeros(9),sel)[0].copy(); E[:,9]+=E[:,6]*d[6]; return sol(([Gs] if gaia else [])+[E],list(range(6))+[6])
    a=f(lambda o:np.ones(len(o),bool)); print('==',n,'all %+.2e +- %.1e (%+.1f)'%(a[0],a[1],a[0]/a[1])); L=[]
    for s in np.unique(o[:,1]): 
        m=(o[:,1]==s).sum(); x=f(lambda o:o[:,1]!=s); L.append((abs(x[0]/x[1]),'without %s (%d nights): %+.2e (%+.1f)'%(name(s),m,x[0],x[0]/x[1])))
    y=np.floor(2000+o[:,0]/365.25)
    for t in np.unique(y): m=(y==t).sum(); x=f(lambda o:np.floor(2000+o[:,0]/365.25)!=t); L.append((abs(x[0]/x[1]),'without %d (%d nights): %+.2e (%+.1f)'%(t,m,x[0],x[0]/x[1])))
    for t in (2003,2005,2008,2011): 
        try: x=f(lambda o:np.floor(2000+o[:,0]/365.25)>=t); L.append((-1,'only from %d: %+.2e +- %.1e (%+.1f)'%(t,*x[:2],x[0]/x[1])))
        except Exception as e: pass
    L.sort(); print('\n'.join('   '+l[1] for l in L[:14]))
