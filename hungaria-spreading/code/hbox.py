"""Border of the Hungaria family from proper elements only (2024 catalogue). No drift is read."""
import numpy as np
P=np.load('hprop.npy'); n,a,e,s,H=P.T; w=(a>1.87)&(a<2.01); hb=np.histogram2d(e[w],s[w],bins=[np.arange(0,.26,.01),np.arange(.2,.6,.01)]); C,eb,sb=hb; bg=np.median(C[C>0]); print('asteroids',w.sum(),'median cell',bg)
pk=np.unravel_index(C.argmax(),C.shape); print('peak e %.3f sin i %.3f count %d'%(eb[pk[0]]+.005,sb[pk[1]]+.005,C.max()))
print('    sin i',' '.join('%4.2f'%q for q in sb[8:26])); [print('e %.2f '%eb[i],' '.join('%4d'%v for v in C[i,8:26])) for i in range(0,20)]
out=(((e<.03)|(e>.13))|((s<.31)|(s>.42)))&w; print('outside wide box',out.sum())
h=np.load('hlist.npy')[:,0]; T=np.load('combm.npy')[:,0]; print('usable: new',np.isin(n,h).sum(),'first',np.isin(n,T).sum(),'| outside wide box: new',(np.isin(n,h)&out).sum(),'first',(np.isin(n,T)&out).sum())
