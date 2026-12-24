from dip1 import *
import json,time
C=json.load(open('dipctl.json')); v=C['2786_48_1_4']; cov=np.array(v['cov']); rng=np.random.default_rng(5); n=0;h=0;h4=0;t0=time.time()
while time.time()-t0<35:
    D=np.sort(rng.choice(cov,(200000,5)),1); D=D[np.diff(D,axis=1).min(1)>.3]; n+=len(D); a=np.zeros(len(D),bool)
    for P in np.arange(6.27,6.341,.014):
        df=np.abs((D[:,:,None]-D[:,None,:]+P/2)%P-P/2)<.03; pr=np.triu(np.ones((5,5)),1).astype(bool); a|=df[:,pr].sum(1)>=4
    h+=a.sum()
print('random five dips, 3+2 (or better) on the Gaia period: %d of %d = %.1e'%(h,n,h/n))
# fall of the combs' own prediction: box means at 627.641 and 633.97, against all windows without a dip
t,y,N,B,L=raw('2786_48_1_4'); mask=np.zeros(len(t),bool)
for c in (610.548,614.983,616.864,621.312,629.517): mask|=abs(t-c)<.1
f,e,s,x=clean(t,y,N,B,24/2.911,8,2.5,mask=mask); c,m,k=boxz(t,e,s,w=.104,step=.01); far=np.isfinite(m)&(c>609.8); 
for q in (610.548,614.983,616.864,621.312,629.517,627.641,633.97,635.84): far&=abs(c-q)>.2
for q in (627.641,633.97,635.84): i=abs(c-q).argmin(); print('second-rate dip predicted at %.3f: %.3f; share of quiet windows as low: %.4f'%(q,m[i],(m[far]<=m[i]).mean()))
print('quiet windows: scatter %.4f, lowest %.3f highest %.3f'%(m[far].std(),m[far].min(),m[far].max()))
# the same moments in 3305, same sector and camera
t,y,N,B,L=raw('3305_48_1_2'); f,e,s,x=clean(t,y,N,B,24/2.729,8,2.5); print('3305 sector 48 camera 1 at the same moments:',[(q,round(float(e[abs(t-q)<.052].mean()),3) if (abs(t-q)<.052).any() else None) for q in (610.548,614.983,616.864,621.312,629.517)],'scatter',round(1.48*np.nanmedian(abs(boxz(t,e,s,w=.104)[1])),4))
# half of the points: odd and even cadences
t,y,N,B,L=raw('2786_48_1_4'); f,e,s,x=clean(t,y,N,B,24/2.911,8,2.5)
print('odd / even cadences:',[(q,round(e[(abs(t-q)<.052)][::2].mean(),3),round(e[(abs(t-q)<.052)][1::2].mean(),3)) for q in (610.548,614.983,616.864,621.312,629.517)])
# spin amplitude inside dips: is it a loss of the whole light (factor) or of one turn's maximum
for q in (610.548,616.864,614.983,621.312,629.517): w=abs(t-q)<.075; mod=(y-e)[w]; X=np.c_[np.ones(w.sum()),mod-1]; z=np.linalg.lstsq(X,y[w],rcond=None)[0]; print('   %.3f level %.3f spin amplitude factor %.2f'%(q,z[0],z[1]))
