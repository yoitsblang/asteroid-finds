import sys; sys.path.insert(0,'F:/Lopside/referee2'); from sfit import *
d=thin(Data(1365,ztf=True)); T4=pickle.load(open('F:/Lopside/referee2/t4.pkl','rb')); which=int(sys.argv[1]); L=int(sys.argv[2]); out=[]
print('points',{int(g):int((d.g==g).sum()) for g in np.unique(d.g)})
# reference: separate ellipsoids refitted with ZTF, same loss
base=pickle.load(open('F:/Lopside/referee2/t1.pkl','rb')); s=SF(d,L)
for (i,h) in (((0,.04),(1,.04)),((0,.12),(1,.12)))[which]:
    x=T4[(i,h)][1]; C,A,R=two(x); C=np.vstack([C,[[0,0,0]]]); A=np.vstack([A,[[.5,h,h]]]); R=np.r_[R,0.]; ph=np.radians(x[3]); R=R+0; 
    co=shape_coef(s.st,C,A,R); 
    # absorb phi0: rotate body by phi0 -> refit coefs of rotated union
    c_,s_=np.cos(ph),np.sin(ph); Z=np.array([[c_,-s_,0],[s_,c_,0],[0,0,1]]); co=shape_coef(s.st,C@Z.T,A,R+ph); a0=co[0]; x0=np.r_[x[0],x[1],x[2]-31.466,x[4],co[1:]]
    print((i,h),'start',s.rep(x0)[0],flush=True); y,c,hist=s.run(x0,it=30,tmax=900); print('   end',s.rep(y)[0],y[:4].round(3),[round(v) for v in hist],flush=True); out.append((c,y,(i,h),L)); pickle.dump(out,open(f'F:/Lopside/referee2/t5_{which}_{L}.pkl','wb'))
