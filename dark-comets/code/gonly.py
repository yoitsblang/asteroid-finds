"""gonly.py N ...: push from the ground alone (no Gaia), and Gaia with a free constant shift along the path; Gaia transits left out in turn come from gres.py"""
import sys; MY=[int(x) for x in sys.argv[1:]]; sys.argv=['x']
from full import *
for n in MY:
    out,o,d,z,_=work(n,verbose=False); q=find(n); print(n,'Gaia CCD rows',q.get('n'),'f %.2f'%q['f'],[k for k in q if k not in('R','x','v')])
    for nme,f in (('all ground',lambda o:np.ones(len(o),bool)),('old',lambda o:o[:,0]<T0G),('new',lambda o:o[:,0]>=T0G)):
        E=ground(o,np.zeros(9),f); m_=E[0].copy(); m_[:,9]+=m_[:,6]*d[6]; x,s,c=sol([m_],list(range(6))+[6]); print('  %-10s without Gaia: push %+.2e +- %.1e (%+.1f errors), %d nights, chi2/n %.2f'%(nme,x,s,x/s,E[1],E[4]))
