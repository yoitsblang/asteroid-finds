import sys; sys.path.insert(0,'F:/AsteroidPairs/comet'); from syn import *
J=lambda s:float((np.datetime64(s)-np.datetime64('1858-11-17'))/np.timedelta64(1,'D'))+2400000.5
O=[(J('2024-08-26')+.3086,244.6,2.6,'26 Aug DECam'),(J('2024-09-11')+.35,248,10,'11 Sep G96'),(J('2024-10-06')+.3,273,10,'6 Oct G96')]; T=[o[0] for o in O]; ast=vec('273021;',T); ea=vec('399',T); R=np.arange(J('2024-05-01'),J('2024-08-23'),3.); s0=vec('273021;',list(R[:40])); 
if len(R)>40: s0=np.vstack([s0,vec('273021;',list(R[40:]))])
out=[]
for r,s in zip(R,s0):
    L=[]
    for k,(t,pa,e,nm) in enumerate(O):
        x0,_=prop(s[:3],s[3:],K,t-r,200); x,_=prop(s[:3],s[3:],K*(1-.01),t-r,200); a0,d0=sky(ast[k,:3]-ea[k,:3]); A,D=sky(x-x0+ast[k,:3]-ea[k,:3]); u=(A-a0)*np.cos(d0)*206265; w=(D-d0)*206265; L.append((np.degrees(np.arctan2(u,w))%360,np.hypot(u,w)))
    c=[((p-o[1]+180)%360-180)/o[2] for (p,_),o in zip(L,O)]; out.append((r,sum(q*q for q in c),L))
m=min(o[1] for o in out)
for r,c,L in out: print(str(np.datetime64('1858-11-17')+np.timedelta64(int(r-2400000.5),'D')),'chi2 %.2f (+%.2f)'%(c,c-m),' '.join('%.0f/%.1f"'%l for l in L))
