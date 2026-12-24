"""when can observers see the moons pass? windows 2027-2028 in which the orbit is seen (or lit) edge-on, V, and the time error"""
import sys; sys.argv=['x']
from geo import *
import csv
F=[z for z in json.load(open('F:/Moons/final.json')) if z['cls']=='A' and not z['one']]; nm={int(r['number']):r['name'] for r in csv.DictReader(open('F:/Moons/pub/moons.csv',encoding='utf8'))}; H0={int(k):v[0] for k,v in json.load(open('F:/Rulers/sizes.json'))['d'].items()}
j0,j1=2461406.5,2462137.5; out=[]; eps=np.radians(23.4392911); M=np.array([[1,0,0],[0,np.cos(eps),-np.sin(eps)],[0,np.sin(eps),np.cos(eps)]])
def cal(j):
    import datetime; return (datetime.datetime(2000,1,1,12)+datetime.timedelta(days=j-2451545)).strftime('%Y-%m-%d')
for z in F:
    n=z['number']
    try: S=vec(n,'500@10',j0,j1,'2d'); E=vec(n,'500@399',j0,j1,'2d')
    except Exception as e: print(n,'ERR',repr(e)[:60]); continue
    lo,la=np.radians(z['lon']),np.radians(z['lat']); p=M@np.array([np.cos(la)*np.cos(lo),np.cos(la)*np.sin(lo),np.sin(la)]); r=np.linalg.norm(S[:,1:],axis=1); d=np.linalg.norm(E[:,1:],axis=1); us,ue=-S[:,1:]/r[:,None],-E[:,1:]/d[:,None]; ls,le=np.degrees(np.arcsin(us@p)),np.degrees(np.arcsin(ue@p)); ph=np.degrees(np.arccos(np.clip((us*ue).sum(1),-1,1))); k=z['k1'] if np.isfinite(z['k1'] or np.nan) else .4; D1=z['D']/np.sqrt(1+k*k); lim=np.degrees(np.arcsin(min(1,.5*D1*(1+k)*1.1/z['a']))); H=H0.get(n) or 12.; T=np.radians(ph); V=H+5*np.log10(r*d/AU**2)-2.5*np.log10(.85*np.exp(-3.33*np.tan(T/2)**.63)+.15*np.exp(-1.87*np.tan(T/2)**1.22)); sunE=np.degrees(np.arccos(np.clip((E[:,1:]*(E[:,1:]-S[:,1:])).sum(1)/d/np.linalg.norm(E[:,1:]-S[:,1:],axis=1),-1,1)))
    tm=np.median(rowsof(n)[:,1]); vis=(sunE>100); w=vis&(np.minimum(abs(ls),abs(le))<lim+z['dpole']); g=vis&(np.minimum(abs(ls),abs(le))<lim)
    ks=np.nonzero(w)[0]
    if not len(ks): continue
    for grp in np.split(ks,np.nonzero(np.diff(ks)>5)[0]+1):
        if len(grp)<4: continue
        b=grp[V[grp].argmin()]; te=z['dP']/z['P']*(S[b,0]-tm); out.append([n,nm.get(n,''),z['P'],cal(S[grp[0],0]),cal(S[grp[-1],0]),cal(S[b,0]),round(float(V[b]),1),'yes' if g[grp].any() else 'only if the tilt is off by its error',round(float(np.abs(le[grp]).min()),1),round(float(np.abs(ls[grp]).min()),1),round(float(lim),1),z['dpole'] and round(z['dpole']),round(100*(k*k/(1+k*k)),1),round(24*2*z['D']/2/(2*np.pi*z['a']/z['P']),1),round(24*np.hypot(te,.04*z['P']),1)])
out.sort(key=lambda x:(x[7]!='yes',x[6]))
with open('F:/Moons/pub/when_to_look.csv','w',newline='',encoding='utf8') as f:
    w=csv.writer(f); w.writerow(['number','name','period_d','from','to','brightest','V_at_brightest','passages_expected','smallest_tilt_seen_from_Earth_deg','smallest_tilt_to_Sun_deg','limit_deg','pole_error_deg','greatest_dip_percent','dip_length_about_h','time_error_about_h']); w.writerows(out)
print(len(out),'windows,',len({x[0] for x in out}),'asteroids'); [print(*x) for x in out[:26]]
