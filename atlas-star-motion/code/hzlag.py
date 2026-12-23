import sys; from lag3 import *
R=pickle.load(open(ARG[0] if ARG else 'hz.pkl','rb'))
for st in R:
    a=R[st]; v=np.c_[a[:,0],a[:,1],a[:,2],a[:,3],0*a[:,0],0*a[:,0],a[:,4],a[:,5],0*a[:,0],0*a[:,0]]; q,s,n,na,ym=years(v,PMB,st,300); E,P,Z,ast,y=nightly(v,PMB,st); print(st,'against JPL Horizons, mean date %.1f, %d nights, %d asteroids: %.1f +- %.1f years behind; constant RA %+.0f Dec %+.0f; RA alone corr %.2f, Dec alone corr %.2f'%(ym,n,na,q[0],s[0],q[2],q[3],np.corrcoef(-P[0],E[0])[0,1],np.corrcoef(-P[1],E[1])[0,1]))
