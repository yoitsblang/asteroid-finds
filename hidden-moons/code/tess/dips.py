from ecl import *
from scipy.optimize import minimize
if len(sys.argv)>3: n,fs,h=int(sys.argv[1]),sys.argv[2].split(","),float(sys.argv[3])
def res(f,h,nh=8,mask=None):
    L=pickle.load(open('F:/Moons/tess/lc/'+f+'.pkl','rb')); t,y,w=prep(L); T=t[-1]-t[0]; c,fb,e,x=despin(t,y,w,24/h+np.linspace(-1.5/T,1.5/T,41) if h else [1.],nh=nh if h else 0,step=2.5); s2=np.median((e*np.sqrt(w))**2)/.4549; return t,e,w/s2,L,fb
if __name__=='__main__':
    for f in fs:
        t,e,w,L,fb=res(f,h); print(f,'spin %.4f'%(24/fb)); g=abs(e)*np.sqrt(w)<8
        # running box 0.12 d: every dip over 6 sigma
        c=np.arange(t[0],t[-1],.02); z=[]
        for u in c:
            k=(abs(t-u)<.06)&g; z.append((w[k]*e[k]).sum()/np.sqrt(w[k].sum()) if k.sum()>4 else 0)
        z=np.array(z); q=z.copy()
        for _ in range(12):
            i=q.argmin()
            if q[i]>-5: break
            k=(abs(t-c[i])<.06)&g; m=(w[k]*e[k]).sum()/w[k].sum(); k2=(abs(t-c[i])<.15)&g; W=w[k2]*np.clip(-e[k2],0,None); tc=(W*t[k2]).sum()/W.sum(); o=np.interp(tc,t,np.arange(len(t))); j=int(o)
            kk=(L['t']>tc-.06)&(L['t']<tc+.06); print('   %.3f  %.1f sigma depth %.3f points %d | star light under it, noise ratio %.2f'%(tc-2459000,z[i],-m,k.sum(),np.nanmedian(L['N'][kk])/np.nanmedian(L['N']))); q[abs(c-c[i])<.25]=0
        print('   greatest rise %.1f sigma'%z.max())
