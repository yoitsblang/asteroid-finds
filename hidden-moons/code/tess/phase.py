import sys; sys.argv=['x']
from geo import *
import pickle
from ecl import prep,despin,LC,sp
F={z['number']:z for z in json.load(open('F:/Moons/final.json'))}; tot=0
for k in ('4350_91_1_3','2500_42_3_2','699_44_4_2','6364_46_3_4','6364_46_4_1','27789_87_1_3','27789_54_1_4'):
    n=int(k.split('_')[0]); z=F[n]; t,y,w=prep(pickle.load(open('lc/'+k+'.pkl','rb')))[:3]; off=2450000 if t[0]<1e5 and t[0]>9000 else 2457000 if t[0]<9000 else 2400000 if t[0]<1e6 else 0; T=np.ptp(t); h=None
    try: h=float(LC[n]['P'])
    except Exception: h=sp.get(n)
    c,fb,e,x=despin(t,y,w,24/h+np.linspace(-1.5/T,1.5/T,31),step=2.) if h and h<16 else despin(t,y,w,[1.],nh=0,step=2.)
    s2=np.median((e*np.sqrt(w))**2)/.4549; w=w/s2; g=abs(e)*np.sqrt(w)<(4.5 if n not in (4350,2500) else 40); t,e,w=t[g],e[g],w[g]; dur=z['D']/(2*np.pi*z['a']/z['P'])
    o=orbit(n); pr=pred(o,t[0]+off-.5,t[-1]+off+.5); sh=np.array([p[0] for p in pr if p[1]=='shadow']); si=np.array([p[0] for p in pr if p[1]!='shadow']); lat=np.mean([p[3] for p in pr]); half=np.median(np.diff(si)); half_s=np.median(np.diff(sh))
    def comb(times,sft): 
        a=b=0
        for x0 in times+sft: i=abs(t+off-x0)<dur/2; a+=(w[i]*e[i]).sum(); b+=w[i].sum()
        return -a/np.sqrt(b) if b>0 else 0
    d=np.linspace(-half/2,half/2,81); A=np.array([comb(si,q) for q in d]); B=np.array([comb(sh,q) for q in d]); u=(A if A.max()>=B.max() else B); nm='sight' if A.max()>=B.max() else 'shadow'; best=d[u.argmax()]; Q,yy,V,s=o['base']; amp=np.hypot(*o['z']); f=o['f']; w_=2*np.pi*f; X=np.c_[V@o['a']*np.cos(w_*o['t'])+V@o['b']*np.sin(w_*o['t']),V@o['b']*np.cos(w_*o['t'])-V@o['a']*np.sin(w_*o['t'])]; X=X-Q@(Q.T@X); cov=np.linalg.inv(X.T@X); sa=np.sqrt(np.trace(cov)/2)/amp*max(1,z['left'])**.5; el=np.mean(si)-o['tm']; err=np.hypot(sa/2/np.pi*o['P'],z['dP']/z['P']*el); ch=min(1,2*max(abs(best),.03*half)/half); print('%-13s P %.4f, half orbit seen %.3f d, tilt %+.1f; best shift %+.3f d (%s) with %.1f sigma, at the predicted time %.1f sigma; error of the prediction %.3f d -> %.1f errors; chance to be this near %.2f'%(k,o['P'],half,lat,best,nm,u.max(),u[40],err,abs(best)/err,ch),flush=True)
