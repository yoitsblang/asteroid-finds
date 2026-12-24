import sys; sys.path.insert(0,'F:/Lopside/referee2'); import pickle,numpy as np; from geom import pole,ang; from obj import *
o=pickle.load(open('F:/Lopside/referee2/obj_1722.pkl','rb')); d=Data(1722,floor=CFG[1722][2]); q=np.load('d_1722.npy')
for lab,pl in (('used by you',(280,-60)),('other published',(110,-66)),('my pair fit A',tuple(o['two'][0][1][:2])),('my pair fit B',tuple(o['two'][1][1][:2]))):
    p=pole(*pl); s=lab+' (%.0f,%.0f): '%pl
    for sec in (46,45,32):
        k=q[:,10]==sec; Bo,Lo=ang(p,q[k,4:7]); Bs,Ls=ang(p,q[k,7:10]); g=(Ls-Lo+180)%360-180; s+=f's{sec} gap {g.min():.1f}..{g.max():.1f} mean {g.mean():.1f} B_obs {Bo.min():.0f}..{Bo.max():.0f} B_sun {Bs.min():.0f}..{Bs.max():.0f} | '
    print(s)
# axes allowed by the gap alone
from collections import defaultdict
k46,k45=q[:,10]==46,q[:,10]==45; G=[]
for l in range(0,360,10):
    for b in range(-88,-28,4):
        p=pole(l,b); g=lambda k:((ang(p,q[k,7:10])[1]-ang(p,q[k,4:7])[1]+180)%360-180).mean(); G.append((l,b,g(k46),g(k45),abs(ang(p,q[k46,4:7])[0]).max(),abs(ang(p,q[k46,7:10])[0]).max()))
G=np.array(G); ok=(G[:,4]<8)&(G[:,5]<14); print('axes that keep both dips in s46 possible (observer <8 deg, Sun <14 deg off the equator): predicted s46 gap range %.1f..%.1f, s45 %.1f..%.1f, ratio s45/s46 %.2f..%.2f'%(G[ok,2].min(),G[ok,2].max(),G[ok,3].min(),G[ok,3].max(),(G[ok,3]/G[ok,2]).min(),(G[ok,3]/G[ok,2]).max()))
# what gap does the ray traced pair show, measured the same way?
from g3 import *; import g4; from g4 import fit
x=o['two'][0][1]; k=(d.g==46)
for lab,x in (('fit A',o['two'][0][1]),('fit B',o['two'][1][1])):
    m=mags(d,*two(x),*x[:4],x[4],disc(3000)); f=10**(-.4*m[k]); f/=np.median(f); T=d.t[k]-2460000; D=np.column_stack([T,f,np.full(k.sum(),.01),np.zeros(k.sum())]); 
    qq=np.load('g4q.npy').copy(); g4.T0=float(np.median(raw(('46_2','46_3'),0)[:,0])); fr=np.ones(13,bool); fr[2]=False; a=fit(D,True,4,qq,fr,deg=0); C,A,R=two(x); w=np.sqrt((A[:,0]*np.sin(R))**2+(A[:,1]*np.cos(R))**2); print(lab,'axis',x[:2].round(0),'gap measured on the pair model: ',(a[1][3:5]*360).round(1),'sum of half widths/d %.3f'%w.sum(),'half widths/d',w.round(3),'density %.0f'%(3*np.pi/(6.674e-11*(29.087*3600)**2)/(A[0].prod()+A[1].prod())))
