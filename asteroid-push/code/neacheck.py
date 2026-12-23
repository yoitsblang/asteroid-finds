"""known pushes (JPL, near-Earth asteroids) through the same programs"""
import sys; sys.argv=['x']; from clean import *; N=np.load('nea.npy'); z=[]
for r in N:
    n=int(r[0]); q=find(n)
    if q is None: continue
    try: w=cleanfit(n)
    except Exception as e: print(n,repr(e)[:80]); continue
    k=q['k']; v,s=w[12]/k,w[13]/k; z.append((v-r[4])/np.hypot(s,r[5])); print('%7d mine %+.2f +- %.2f  JPL %+.2f +- %.2f  (1e-14 AU/d2)  difference %+.1f errors | Gaia transits %d dropped %d | old %+.2f+-%.2f new %+.2f+-%.2f'%(n,v*1e14,s*1e14,r[4]*1e14,r[5]*1e14,z[-1],w[5],w[27],w[8]/k*1e14,w[9]/k*1e14,w[10]/k*1e14,w[11]/k*1e14),flush=True)
z=np.array(z); print(len(z),'mean %.2f scatter %.2f'%(z.mean(),z.std()))
