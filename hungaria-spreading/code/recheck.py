"""Check of the referee's two objections: (1) the same distance cut for members and non-members; (2) drift against place for forward and backward spinners."""
import json,numpy as np
from hun4 import *
V,S=T[:,12],T[:,13]; g=lambda r:'slope %+5.1f +- %4.1f (%.1f), at centre %+.2f +- %.2f, n %d'%(r[0][0],r[0][1],r[0][0]/r[0][1],r[0][2],r[0][3],r[1]); inx=abs(x)<=1; zone=(a>1.87)&(a<2.01)
print('members |x|<=1       ',g(line(da,V,S,mem)))
print('members |x|>1        ',g(line(da,V,S,infam&~inx&zone)))
for nm,w in (('all',out),('new sample',out&new),('first sample',out&~new)): print('non-members %-12s no cut'%nm,g(line(da,V,S,w)),'\n                         |x|<=1',g(line(da,V,S,w&inx)),'\n                         |x|>1 ',g(line(da,V,S,w&~inx)) if (w&~inx).sum()>8 else '')
for nm,c,cs in (('old',8,9),('new',10,11),('Gaia',6,7)): print('non-members |x|<=1',nm,g(line(da,T[:,c],T[:,cs],out&inx)),'| members',g(line(da,T[:,c],T[:,cs],mem)))
# how far outside is the control group: density of members' halo
print('non-members: e, sin i quartiles',np.percentile(e[out&inx],[10,50,90]).round(3),np.percentile(s[out&inx],[10,50,90]).round(3))
sp={int(r[0]):r for r in np.load('spin.npy')}; print('spin.npy columns',np.load('spin.npy').shape,np.load('spin.npy')[0])
