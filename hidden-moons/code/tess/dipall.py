"""every light curve: single dips over 7 sigma in 0.12 d, away from stars and edges"""
from dips import res
from ecl import *
for f in sorted(glob.glob('lc/*.pkl')):
    k=os.path.basename(f)[:-4]; n=int(k.split('_')[0])
    try: h=float(LC[n]['P'])
    except Exception: h=sp.get(n)
    try: t,e,w,L,fb=res(k,h if h and h<16 else None)
    except Exception as x: continue
    if t[-1]-t[0]<5: continue
    g=abs(e)*np.sqrt(w)<9; c=np.arange(t[0],t[-1],.02); z=np.zeros(len(c)); N0=np.nanmedian(L['N'])
    for i,u in enumerate(c):
        q=(abs(t-u)<.06)&g
        if q.sum()>5: z[i]=(w[q]*e[q]).sum()/np.sqrt(w[q].sum())
    s=1.4826*np.median(abs(z-np.median(z))); r=z/max(s,1); o=[]; q=r.copy()
    for _ in range(15):
        i=q.argmin()
        if q[i]>-5.5: break
        kk=abs(L['t']-c[i])<.06; gg=(abs(t-c[i])<.06)&g; near=min(abs(t-c[i]+.3).min(),1)+min(abs(t-c[i]-.3).min(),1); nr=np.nanmedian(L['N'][kk])/N0
        if near<.1 and nr<1.6: o.append('%.2f(%.1fs %.0f%%)'%(c[i]-2459000,-q[i],-100*(w[gg]*e[gg]).sum()/w[gg].sum()))
        q[abs(c-c[i])<.25]=0
    print(k,'V%.1f'%np.nanmedian(L['V']),'orbit %.3f'%d[n]['P'],'scatter factor %.1f, greatest rise %.1f |'%(s,r.max()),' '.join(o),flush=True)
