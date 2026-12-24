import sys; sys.path.insert(0,'F:/Lopside/referee2'); from data import *
L=[]
for s,n,db in ((68,3,.0125),(49,3,.0125),(45,1,.025)):
    q=tess(49938,s,n,db=db); q=q[np.isfinite(q[:,1])&(q[:,2]<.5)]; L.append(q); print(s,len(q),np.median(q[:,2]))
np.save('d_49938.npy',np.vstack(L))
