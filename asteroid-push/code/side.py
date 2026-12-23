"""Control 2 of test B: the push against the two sideways parts of the spin axis (must be zero): in the orbit plane, towards ecliptic x and across it. Also test B repeated with the table as it stands now."""
import spintest as SM; from spintest import *; import json
rng=np.random.default_rng(9); J=json.load(open('bft.json')); D_,C_=J['d'],J['cols']; la,lo=C_.index('spins.lat.value'),C_.index('spins.long.value') if 'spins.long.value' in C_ else C_.index('spins.lon.value'); O=np.load('normal.npy'); on={int(r[0]):r[1:4] for r in O}; e=np.radians(23.4392911)
def ax(n):
    v=D_.get(str(n)); 
    if not v or not v[la]: return None
    p=[(a,b) for a,b in zip(v[la],v[lo]) if a is not None and b is not None]; n_=on[n]; u1=np.cross(n_,[1,0,0]); u1=np.cross(u1/np.linalg.norm(u1),n_); u1/=np.linalg.norm(u1); u2=np.cross(n_,u1); o=[]
    for b_,l_ in p:
        b,l=np.radians(b_),np.radians(l_); x,y,z=np.cos(b)*np.cos(l),np.cos(b)*np.sin(l),np.sin(b); s=np.array([x,y*np.cos(e)-z*np.sin(e),y*np.sin(e)+z*np.cos(e)]); o.append((s@n_,s@u1,s@u2))
    return np.mean(o,0)
A=np.array([ax(int(n)) if (int(n) in on and ax(int(n)) is not None) else [np.nan]*3 for n in T[:,0]]); print('check: axis part along the orbit normal against the one used: largest difference %.3f'%np.nanmax(abs(A[:,0]-co)))
for nm,c in (('spin axis, along the orbit normal',co),('in the orbit plane, part 1',A[:,1]),('in the orbit plane, part 2',A[:,2])):
    K,s,n,f=fit(T[:,12],T[:,13],G*c,ok&np.isfinite(c),300,rng); print('  %-36s %6d K = %+.2f +- %.2f e-4 (%+.1f errors)'%(nm,n,K*1e4,s*1e4,K/s))
