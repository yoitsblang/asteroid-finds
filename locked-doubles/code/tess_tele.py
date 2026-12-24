"""numbers for a telegram: period of the eclipses from their own times, depth against the uncovered pair, amplitude outside, solar phase"""
import sys; f=sys.argv[1]; sys.argv=['x','none']; exec(open('F:/Lopside/tess/two.py',encoding='utf8').read().split("if __name__")[0]); from tessast import get; import urllib.parse,datetime
z=pickle.load(open(f'F:/Lopside/tess/two_{f}.pkl','rb')); d=fold(f); k,a,el,sh,tl=z['best'][0][1:]
def tilt(v,z_): la=np.arcsin(v[2])+np.radians(z_); lo=np.arctan2(v[1],v[0]); return np.array([np.cos(la)*np.cos(lo),np.cos(la)*np.sin(lo),np.sin(la)])
g=np.arange(400)/400; m=lc2(2*np.pi*g-sh,tilt(d['Se'],tl),tilt(d['Oe'],tl),k,a,el,40,False)[0]; m0=lc2(2*np.pi*g-sh,tilt(d['Se'],tl),tilt(d['Oe'],tl),k,1e4,el,40,False)[0]
ok=np.isfinite(d['F']); s=np.median(d['F'][ok]/np.interp(d['q'][ok],g,m,period=1)); m*=s; m0*=s; r=d['F']/np.interp(d['q'],g,m0,period=1); ev=np.interp(d['q'],g,m/m0,period=1)<.995; print(f,'model depth of events (mag)',[round(float(-2.5*np.log10((m/m0)[w].min())),2) for w in(slice(0,200),slice(200,400))])
c=[(sh/2/np.pi)%1,(sh/2/np.pi+.5)%1]; dist=lambda q,x:abs((q-x+.5)%1-.5)
for x in c:
    n=dist(d['q'],x)<.1; b=np.nansum if 0 else np.nanmin; o=np.sort(r[n])[:3].mean(); print('  event near phase %.2f: measured lost light %.3f = %.2f mag, against the same pair uncovered; least size ratio %.2f'%(x,1-o,-2.5*np.log10(o),np.sqrt((1-o)/o) if o>.5 else 1)); print('   half width (turns) of the event in the model %.3f'%(((m/m0<.995)&(dist(g,x)<.15)).sum()/400/2))
out=~ev&ok; print('  amplitude outside events %.2f mag (model, uncovered %.2f)'%(2.5*np.log10(np.percentile(d['F'][out],98)/np.percentile(d['F'][out],2)),2.5*np.log10(m0.max()/m0.min())))
t,q,y,W=d['raw']; P=d['P']/24; T=[];E=[];S=[]
o_=np.argsort(t); t,q,y,W=t[o_],q[o_],y[o_],W[o_]; li=(t-t[0])/P; of=np.angle(np.exp(2j*np.pi*(q-li)).mean())/2/np.pi; ph=q+np.round(li+of-q)
n0=np.round(ph-q).astype(int)
for i,x in enumerate(c):
    for n in np.unique(n0):
        u=ph-n-x; w=(abs(u)<.12)|(abs(u-1)<.0); w&=W>.3
        if w.sum()<5 or not((u[w]<-.02).any() and (u[w]>.02).any()): continue
        sg=d['sg']; G=np.arange(-.05,.0501,.001); X=[]
        for v in G:
            mm=np.interp(q[w]-v,g,m,period=1); s_=(mm*y[w]).sum()/(mm*mm).sum(); X.append((((y[w]-s_*mm)/sg)**2).sum())
        X=np.array(X); j=X.argmin()
        if j in(0,len(G)-1): continue
        cv=(X[max(j-8,0)]+X[min(j+8,len(G)-1)]-2*X[j])/2/.008**2; T.append((n+x+G[j])); E.append(n+x); S.append(1/np.sqrt(max(cv,1)/max(X[j]/max(w.sum()-2,1),1)))
T,E,S=map(np.array,(T,E,S)); tt=np.interp(T,ph,t); A_=np.c_[np.ones(len(E)),E]; ww=1/np.hypot(S,.002)
for _ in range(10):
    x=np.linalg.lstsq(A_*ww[:,None],tt*ww,rcond=None)[0]; rr=(tt-A_@x)*24
    ww=1/np.hypot(S,.002)/np.sqrt(1+(rr/24/P/np.hypot(S,.002)/3)**2)
C=np.linalg.inv((A_*ww[:,None]).T@(A_*ww[:,None])); chi=np.sqrt(np.sum((rr/24*ww)**2)/(len(E)-2)); print('  %d events timed; period as seen from Earth %.3f +- %.3f h; scatter of the times %.0f min (MAD)'%(len(E),x[1]*24,np.sqrt(C[1,1])*max(chi*24, P*24),60*1.4826*np.median(abs(rr))),'| spin of the model %.4f h'%d['P'])
u=int(f.split('_')[0]); b=dict(format='text',COMMAND=f"'{u};'",CENTER="'500@-95'",EPHEM_TYPE='OBSERVER',START_TIME=f"'JD{t.min():.2f}'",STOP_TIME=f"'JD{t.max():.2f}'",STEP_SIZE="'2d'",QUANTITIES="'9,43'",CSV_FORMAT='YES'); h=get('https://ssd.jpl.nasa.gov/api/horizons.api?'+urllib.parse.urlencode(b)).decode(); L=[l.split(',') for l in h[h.find('$$SOE')+5:h.find('$$EOE')].strip().split('\n')]; print('  first/last',L[0][:7],L[-1][:7])
