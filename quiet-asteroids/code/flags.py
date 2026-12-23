"""The rule of the search: extra light in the same sense in two or more pictures at different places (30 arcsec or more), together over 5 errors and 3%, two single readings over 2 errors. Both signs. Writes meas/flags.pkl"""
import pickle,numpy as np
Z=np.load('meas/wscore.npz'); T,r,z,se=Z['T'],Z['r'],Z['z'],Z['se']; a=T[:,1].astype(int); R=pickle.load(open('F:/AsteroidPairs/data/orb.pkl','rb')); o=np.argsort(a,kind='stable'); u,s=np.unique(a[o],return_index=True); out={}; two=0
for sg in (1,-1):
    F=[]
    for k,(b,e) in enumerate(zip(s,np.r_[s[1:],len(o)])):
        i=o[b:e]
        if len(i)<2: continue
        d=np.hypot((T[i,8]-T[i[0],8])*np.cos(np.radians(T[i,9])),T[i,9]-T[i[0],9])*3600
        if d.max()<30: continue
        two+=sg>0; w=1/se[i]**2; m=(w*r[i]).sum()/w.sum(); q=m*np.sqrt(w.sum()); hi=i[(sg*z[i])>2]
        if sg*q>5 and sg*m>.027 and len(hi)>=2:
            dd=np.hypot((T[hi,8]-T[hi[0],8])*np.cos(np.radians(T[hi,9])),T[hi,9]-T[hi[0],9])*3600; F.append((u[k],m,q,dd.max()>30,i))
    out[sg]=F; print('sign %+d: %d flags, %d with the two high readings at different places'%(sg,len(F),sum(f[3] for f in F)))
    for f in F: print('   %-22s %+.1f%% (%.1f)%s'%(R[f[0]][0][:22],92.1*f[1],f[2],' places' if f[3] else ''),[(round(92.1*r[j],1),round(z[j],1),round(T[j,12],2)) for j in f[4]])
print(len(T),'readings',len(u),'asteroids,',two,'with two places'); pickle.dump(out,open('meas/flags.pkl','wb'))
