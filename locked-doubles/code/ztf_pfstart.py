"""polefree.py with many starts for the two bodies. pfstart.py N dist,dist"""
import sys; N_=sys.argv[1]; DS=sys.argv[2]; src=open('F:/Lopside/ztf/polefree.py',encoding='utf8').read(); a,b=src.split("for A in AS:\n",1); sys.argv=['polefree.py',N_,'0',DS]; exec(a)
import itertools; ALL=[]
for A in AS:
    mk=lambda u:np.array([u[4],float(A),u[5],u[6]]); L0=[]; x2=o[min((k for k in o if k not in('one','touch')),key=lambda k:abs(float(k)-float(A)))][2][1]; f=lambda u:1e6 if bad(mk(u)) else C(u[:4],mk(u),x0=x2+.02,it=4)[0]; sh0=o[min((k for k in o if k not in('one','touch')),key=lambda k:o[k][0])][1][3]
    for k0,el0,t in itertools.product((.65,.92),(.65,.85),((0,0),(.09,0),(-.09,0),(0,.09),(0,-.09))):
        u=np.r_[o['one'][0][:2],t,k0,el0,sh0]; v=min((f(np.r_[u[:6],sh0+s_]),s_) for s_ in(-.06,0,.06)); L0.append((v[0],tuple(np.r_[u[:6],sh0+v[1]])))
    L0.sort(); be=(1e9,)
    for c0,u0 in L0[:3]:
        u,c=nm_(f,np.array(u0),(.006,.01,.04,.04,-.08,-.06,.04),160); be=min(be,(c,tuple(u)))
    u,c=nm_(f,np.array(be[1]),(.003,.005,.02,.02,-.04,-.03,.02),120); r2=C(u[:4],mk(u),28,x0=x2+.02,it=60); P_=mk(u); show('apart %.2f R'%P_[1],u,r2,P_); print('       ratio %.2f long/short %.2f density %.2f'%(P_[0],1/P_[2],3*np.pi*P_[1]**3/(6.674e-11*(sp['P']*3600)**2)/1000),flush=True); OUT[A]=(u,P_,r2); pickle.dump(OUT,open(f'F:/Lopside/ztf/pfs_{N}.pkl','wb'))
