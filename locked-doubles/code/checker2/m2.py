import sys; sys.path.insert(0,'F:/Lopside/referee2'); from data import *
L=[tess(9670,35,2,db=.0125),tess(9670,99,1,db=.0125)]; [print(len(q),np.median(q[:,2])) for q in L]; q=np.vstack(L); q=q[np.isfinite(q[:,1])]; np.save('d_9670.npy',q)
