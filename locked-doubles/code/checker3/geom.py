import sys; sys.path.insert(0,'F:/Lopside/referee3'); from fold import clean,W; import numpy as np
def pole(l,b): l,b=np.radians(l),np.radians(b); return np.array([np.cos(b)*np.cos(l),np.cos(b)*np.sin(l),np.sin(b)])
def basis(p): x=np.cross([0,0,1],p); x/=np.linalg.norm(x); return x,np.cross(p,x)
def ang(p,V): x,y=basis(p); return np.degrees(np.arcsin(V@p)),np.degrees(np.arctan2(V@y,V@x))%360
Q={1365:[(325,58,31.466),(152,48,31.464)],49938:[(92,-62,25.105)]}
if __name__=='__main__':
    for n in Q:
        for (l,b,Ps) in Q[n]:
            p=pole(l,b); print(n,'pole',l,b)
            for (m,s) in W:
                if m!=n: continue
                R=clean(m,s)[0]; T=R[:,0]; Bo,Lo=ang(p,R[:,5:8]); Bs,Ls=ang(p,R[:,8:11]); i=[0,len(T)//2,-1]; d=(Ls-Lo+180)%360-180; bis=R[:,5:8]+R[:,8:11]; bis/=np.linalg.norm(bis,axis=1)[:,None]; Bb,Lb=ang(p,bis); rate=np.polyfit(T,np.unwrap(np.radians(Lb)),1)[0]/2/np.pi; Pn=1/(24/Ps/24*1.0-0) if 0 else Ps/24; syn=24/(1/Pn-rate); eb,el=np.degrees(np.arcsin(R[i,7])),np.degrees(np.arctan2(R[i,6],R[i,5]))%360
                print(f'  s{s} B_obs',Bo[i].round(1),'B_sun',Bs[i].round(1),'sun-obs longitude',d[i].round(1),'phase',R[i,4].round(1),'synodic P %.3f'%syn,'ecl lon/lat of LOS',el.round(0),eb.round(1))
