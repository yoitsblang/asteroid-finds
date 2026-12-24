import pickle,sys,io,contextlib,numpy as np
code=open('F:/Lopside/ztf/polefree.py',encoding='utf8').read().split("x1=o['one'][1][1]")[0]; B=np.array
for N in (1365,6674,9670,49938,66770):
    sys.argv=['polefree.py',str(N),'0','touch']; ns={'__name__':'x'}; exec(code,ns); O=pickle.load(open(f'F:/Lopside/ztf/pf_{N}_0_touch.pkl','rb')); sp=ns['sp']; span=ns['z']['jd'].max()-2457200; r=[]
    for k,v in O.items(): r.append((k,sp['P']/(1+v[0][1]*sp['P']/24/span)))
    k=min((k for k in O if k not in('one','touch')),key=lambda k:O[k][2][0]); u,p,q=O[k]; M=ns['M_']@ns['Rm'](u[2:4]); z=M[:,2]; e=np.radians(23.4393); ec=np.array([z[0],np.cos(e)*z[1]+np.sin(e)*z[2],-np.sin(e)*z[1]+np.cos(e)*z[2]]); 
    # cost of a drift: curvature
    F=ns['F']; x0=q[1]; c=[ns['C'](np.r_[u[0]-h*.7,u[1]+h,u[2:4]],p,x0=x0+.02,it=8)[0] for h in (-.01,0,.01)]; cur=(c[0]+c[2]-2*c[1])/1e-4; sd=np.sqrt(2/cur) if cur>0 else np.nan
    print(N,'published',sp['P'],' '.join('%s %.4f'%a for a in r),'| best',k,'+- %.4f h'%(sp['P']**2/24/span*sd),'| axis ecliptic lon %.0f lat %.0f'%(np.degrees(np.arctan2(ec[1],ec[0]))%360,np.degrees(np.arcsin(ec[2]))),'published',sp['lam'],sp['bet'])
