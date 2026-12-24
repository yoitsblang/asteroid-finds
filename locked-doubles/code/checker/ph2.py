"""6916: same photometry on frames summed by five (17 minutes)"""
import sys,pickle,numpy as np; from ph import load,curve
tag=sys.argv[1]; nb=int(sys.argv[2]); d=load(tag); g=d['good']&(d['q']==0); n=len(g)//nb; ix=np.arange(n*nb).reshape(n,nb); w=g[ix].astype(float); c=w.sum(1); m=lambda a:np.where(c>0,(np.where(w>0,a[ix],0)*w).sum(1)/np.maximum(c,1),np.nan); full=lambda a:a[ix].mean(1)
P={k:m(np.nan_to_num(v)).astype(np.float32) for k,v in d['P'].items()}; e=dict(P=P,t=full(d['t']),q=np.zeros(n,int),x=full(d['x']),y=full(d['y']),V=full(d['V']),dist=full(d['dist']),ph=full(d['ph']),good=c>=nb-1); print('binned frames',n,'good',e['good'].sum(),flush=True)
O=dict(t=e['t'],q=e['q'],V=e['V'],dist=e['dist'],ph=e['ph'],x=e['x'],y=e['y']); vx,vy=np.median(np.diff(e['x'])),np.median(np.diff(e['y'])); h=np.hypot(vx,vy); px,py=-vy/h,vx/h
for nm,kw in dict(main={},small=dict(rad=1.5),noring=dict(ring=False),ghost1=dict(shift=(2.6*px,2.6*py)),ghost2=dict(shift=(-2.6*px,-2.6*py))).items(): O[nm],O[nm+'_S'],O[nm+'_R']=curve(e,**kw); print(nm,'n',np.isfinite(O[nm]).sum(),'median %.1f'%np.nanmedian(O[nm]),flush=True)
pickle.dump(O,open(f'lc_{tag}.pkl','wb'))
