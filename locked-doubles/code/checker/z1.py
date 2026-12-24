from zt import *
for n in (16941,6916):
    m=MOD[n][0]; sp,z=zload(n,m); p=free(n); L,L0,O,S=lights(p,z); E=-2.5*np.log10(L/L0); print(n,'P',sp.P)
    for q in range(z['sea'].max()+1):
        w=z['sea']==q; print(' season %d JD %.0f-%.0f n %3d Earth lat %4.0f..%4.0f Sun lat %4.0f..%4.0f phase angle %4.1f..%4.1f | loss>.05: %2d on %2d nights  loss>.1: %2d on %2d nights'%(q,z['jd'][w].min(),z['jd'][w].max(),w.sum(),z['lo'][w].min(),z['lo'][w].max(),z['ls'][w].min(),z['ls'][w].max(),*np.degrees([z['al'][w].min(),z['al'][w].max()]),(E[w]>.05).sum(),len(set(z['ngt'][w&(E>.05)])),(E[w]>.1).sum(),len(set(z['ngt'][w&(E>.1)]))))
    pickle.dump((z,E,L,L0),open(f'z1_{n}.pkl','wb'))
