import sys; sys.argv=['x']
import json,pickle,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from ecl import prep,despin,LC,sp
F={z['number']:z for z in json.load(open('F:/Moons/final.json'))}
L=['4350_91_1_3','2500_42_3_2','699_44_4_2','6364_46_3_4','6364_46_4_1','27789_87_1_3']; fig,A=plt.subplots(6,2,figsize=(13,17),gridspec_kw=dict(width_ratios=[2,1]))
for k,(a,b) in zip(L,A):
    n=int(k.split('_')[0]); z=F[n]; t,y,w=prep(pickle.load(open('lc/'+k+'.pkl','rb')))[:3]; T=np.ptp(t); h=None
    try: h=float(LC[n]['P'])
    except Exception: h=sp.get(n)
    c,fb,e,x=despin(t,y,w,24/h+np.linspace(-1.5/T,1.5/T,31),step=2.) if h and h<16 else despin(t,y,w,[1.],nh=0,step=2.)
    dur=z['D']/(2*np.pi*z['a']/z['P']); st=dur/3; m=((t-t[0])/st).astype(int); B=np.bincount(m,w); V=np.bincount(m,w*e)/np.where(B>0,B,np.nan); tt=t[0]+(np.arange(len(V))+.5)*st; r=1.4826*np.nanmedian(abs(V-np.nanmedian(V))); a.plot(tt,100*V,'.-',lw=.5,ms=4); a.set_title('%s P %.3f d dur %.1f h spin %s h; scatter %.1f%%'%(k,z['P'],24*dur,h,100*r)); a.set_ylim(-100*max(8*r,.05),100*max(6*r,.04))
    best=None
    for u in np.linspace(-.15,.15,7):
        P=z['P']*(1+u*z['P']/T); mm=max(6,int(np.ceil(3*P/dur))); mm+=mm%2; bb=np.minimum(((t/P)%1*mm).astype(int),mm-1); AA,BB=np.bincount(bb,w*e,mm),np.bincount(bb,w,mm); A3,B3=AA+np.roll(AA,1)+np.roll(AA,-1),BB+np.roll(BB,1)+np.roll(BB,-1); o=-(A3+np.roll(A3,mm//2))/np.sqrt(np.maximum(B3+np.roll(B3,mm//2),1e-9)); j=o.argmax()
        if best is None or o[j]>best[0]: best=(o[j],P,j/mm,A3[j]/B3[j],A3[(j+mm//2)%mm]/B3[(j+mm//2)%mm],AA/np.where(BB>0,BB,np.nan),mm)
    o,P,ph,d1,d2,f,mm=best; b.plot((np.arange(mm)+.5)/mm,100*f,'o-',ms=4); b.axvline(ph+.5/mm,c='r',lw=.5); b.axvline((ph+.5+.5/mm)%1,c='r',lw=.5); b.set_title('fold %.4f d; dips %.1f%% and %.1f%%'%(P,100*d1,100*d2)); print(k,'P %.4f'%P,'%.1f sigma, dips %.1f%% %.1f%%'%(o,100*d1,100*d2),'cycles %.1f'%(T/P))
    for q in range(-2,60):
        for hh in (0,.5):
            x0=(np.floor(t[0]/P)+q+ph+.5/mm+hh)*P
            if t[0]<x0<t[-1]: a.axvline(x0,c='r',lw=.4,alpha=.6)
fig.tight_layout(); fig.savefig('fold.png',dpi=70)
