src=open('gphot.py',encoding='utf8').read(); src=src[:src.index("INJ=float")]; exec(src)
z,T,m,B,us,ue,d_=model(6364); o=orbit(6364)
x=None; w=np.ones(len(m))
for _ in range(6): x=np.linalg.lstsq(B*w[:,None],m*w,rcond=None)[0]; e=m-B@x; s=1.4826*np.median(abs(e)); w=np.sqrt(1/(1+(e/2.5/s)**2))
i=np.argsort(-e)[:8]; p=dim(o,z,T,us,ue,d_,0.)[0]; print('faintest passages:'); [print('  JD %.3f loss %.1f%% predicted %.1f%%'%(T[j],100*(1-10**(-.4*e[j])),100*p[j])) for j in i]
near=abs(T-2458606)<12; print('all passages near May 2019:'); [print('  JD %.3f G %.3f loss %+.1f%% predicted %.1f%%'%(T[j],m[j],100*(1-10**(-.4*e[j])),100*p[j])) for j in np.nonzero(near)[0]]
S0=(p*e).sum(); al=np.linspace(0,2*np.pi,721)[1:-1]; al=al[(al>.35)&(al<2*np.pi-.35)&(abs(al-np.pi)>.35)]; R=np.array([(lambda q:(q*e).sum()/np.sqrt((q*q).sum()) if q.max()>.01 else 0)(dim(o,z,T,us,ue,d_,a,ns=15)[0]) for a in al]); st=S0/np.sqrt((p*p).sum()); print('statistic %.3f; other angles as high: %d of %d, greatest %.3f'%(st,(R>=st).sum(),len(R),R.max()))
rng=np.random.default_rng(4); N=200000; c=0
E_=e.copy(); 
for _ in range(20): Q=np.array([rng.permutation(E_) for _ in range(5000)]); c+=((Q@p)>=S0).sum()
print('shuffled brightness as high: %d of 100000'%c)
# single CCD values and positions of these passages: anything odd?
X=A[A[:,0]==6364]; t=X[:,1]+(2455197.5 if X[0,1]<1e5 else 0)
for q in (2458602.442,2458603.619,2458607.121,2458607.195): k=abs(t-q)<.01; print(q,'CCDs',k.sum(),'G',np.unique(np.round(X[k,17],3)),'rejected',np.nanmean(X[k,20]),'residual mas %.2f'%np.nanmean(X[k,19]))
