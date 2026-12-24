from kscan import *
n,m=16941,23621; b=pickle.load(open('pf_16941_23621_b.pkl','rb')); txt,h,src=models(n)[m]; F=Fit(n,txt,h); r=F.r; ph=F.sp.phase(r[:,1],r[:,24]); al0=rot(r[:,15:18]@F.sp.M,ph); 
p=np.array([.8,2.2,.68,.85,.78,.96,np.radians(198),0,0]); k,g,e1,f1,e2,f2,sh,t1,t2=p; Ce,A,B,C=pair(k,1.,e1,e2,f1,f2); a=g*(A[0]+A[1]); m1=1/(1+k**3); Ce=np.array([-a*(1-m1),a*m1]); c,s=np.cos(sh),np.sin(sh); T=np.array([[c,s,0],[-s,c,0],[0,0,1.]]); O=rot(r[:,21:24]@F.sp.M,ph)@T.T; S=rot(r[:,18:21]@F.sp.M,ph)@T.T
al=al0@T.T
for N in (20,40,80):
    L,X,Y=lcv(O,S,Ce,A,B,C,N,.1); y=(X*al[:,0]+Y*al[:,1])*F.k*F.w; y=y-F.Q@(F.Q.T@y); q=scan(F.B[:,0],F.B[:,1],F.w,F.Q,y,F.tt,np.zeros(1))[0]; print(N,'offset',100*q[1:],'part from fixed offset %.1f of all %.1f'%(q[0],(y**2).sum()),'X spread',np.round(np.percentile(X,[0,10,50,90,100]),2),'Y',np.round(np.percentile(Y,[0,10,50,90,100]),2))
lat=np.degrees(np.arcsin(O[:,2])); az=np.degrees(np.arctan2(O[:,1],O[:,0])); i=np.argsort(X); print('latitudes',np.round(np.percentile(lat,[0,25,50,75,100]))); print('most extreme X at (az,lat):',[(round(X[j],2),round(az[j]),round(lat[j])) for j in np.r_[i[:5],i[-5:]]])
fx=(F.B[:,0]*q[1]+F.B[:,1]*q[2])*F.w; fx=fx-F.Q@(F.Q.T@fx); rest=y-fx; j=np.argsort(-rest**2)[:8]; raw=(X*al[:,0]+Y*al[:,1]); print('rest total %.1f, eight largest hold %.1f'%((rest**2).sum(),(rest[j]**2).sum())); 
for z in j: print('  az %.0f lat %.0f al (%.2f,%.2f,%.2f) raw %.2f R, rest %.1f sigma, data %.1f'%(az[z],lat[z],*al[z],raw[z],rest[z],F.e[z]))
# sun pole part: include z of the light and the true sunward direction
def Zpart():
    return None
