import re,os
src=open('gphot.py',encoding='utf8').read(); src=src[:src.index("INJ=float")]; exec(src)
for n in (6364,4350,4875,3514):
    z,T,m,B,us,ue,d_=model(n); o=orbit(n); y=m; w=np.ones(len(y))
    for _ in range(6): x=np.linalg.lstsq(B*w[:,None],y*w,rcond=None)[0]; e=y-B@x; s=1.4826*np.median(abs(e)); w=np.sqrt(1/(1+(e/2.5/s)**2))
    p,sa=dim(o,z,T,us,ue,d_,0.); i=np.argsort(-p)[:14]; i=i[p[i]>.003]; print(n,'spread %.3f; tilt to the line of sight at these passages'%s); 
    for j in sorted(i): print('   JD %.3f predicted loss %.1f%% seen %+.1f%% (tilt seen %.1f, sun %.1f)'%(T[j],100*p[j],100*(1-10**(-.4*e[j])),np.degrees(np.arcsin(ue[j]@o['pole'])),np.degrees(np.arcsin(us[j]@o['pole']))))
    q=p>.003; print('   mean of these %.1f+-%.1f%%, others %.1f+-%.1f%%; robust: medians %.1f and %.1f'%(100*(1-10**(-.4*e[q].mean())),92.1*s/np.sqrt(q.sum()),92.1*e[~q].mean(),92.1*s/np.sqrt((~q).sum()),92.1*np.median(e[q]),92.1*np.median(e[~q])))
