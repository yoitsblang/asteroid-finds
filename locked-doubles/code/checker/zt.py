"""referee: ZTF alert brightness, own code"""
import sys,json,pickle,numpy as np; sys.path[:0]=['F:/Lopside/referee','F:/Lopside/referee/tess']
from joint import *; import pairfit as PF; from shapev import lcv; from shape3 import pair
MOD={16941:(23621,'pf_16941_23621_b'),6916:(19667,'pf_6916_19667_b')}
un=lambda V:V/np.linalg.norm(V,axis=1)[:,None]
def zload(n,m,gap=90):
    R=json.load(open(f'F:/Lopside/ztf/fink_{n}.json')); g=lambda k:np.array([r.get(k) if r.get(k) is not None else np.nan for r in R],float); o=np.argsort(g('i:jd'))
    z={k:g('i:'+k)[o] for k in ('jd','magpsf','sigmapsf','fid','distnr','magnr','ssdistnr','diffmaglim','rb','drb','chipsf','classtar','neargaia','maggaia','nid','ra','dec','ndethist')}
    t=z['jd']+(15+69.18)/86400; J=(2458780.5,2461400.5); s,e=vecs(n,'500@10',*J),vecs(n,'500@399',*J)
    from scipy.interpolate import CubicSpline; s,e=CubicSpline(s[:,0],s[:,1:])(t),CubicSpline(e[:,0],e[:,1:])(t); rs,re=np.linalg.norm(s,axis=1),np.linalg.norm(e,axis=1)
    sp=Spin(models(n)[m][0]); z.update(S=-un(s)@sp.M,O=-un(e)@sp.M,rs=rs,re=re,ph=sp.phase(t,re),red=z['magpsf']-5*np.log10(rs*re)); z['al']=np.arccos(np.clip((z['S']*z['O']).sum(1),-1,1)); z['lo']=np.degrees(np.arcsin(z['O'][:,2])); z['ls']=np.degrees(np.arcsin(z['S'][:,2])); z['sea']=np.cumsum(np.r_[0,np.diff(z['jd'])>gap]); z['ngt']=np.floor(z['jd']+.0).astype(int); return sp,z
def lights(p,z,N=40):
    """light of the pair with and without mutual covers and shadows"""
    k,g,e1,f1,e2,f2,sh,t1,t2=p; Ce,A,B,C=pair(k,1.,e1,e2,f1,f2); a=g*(A[0]+A[1]); m1=1/(1+k**3); Ce=np.array([-a*(1-m1),a*m1])
    c,s=np.cos(sh),np.sin(sh); T=np.array([[c,s,0],[-s,c,0],[0,0,1.]]); x,y=np.radians(t1),np.radians(t2); K=np.array([[1,0,y],[0,1,-x],[-y,x,1.]]); K,_=np.linalg.qr(K); K*=np.sign(np.diag(K))
    O=rot(z['O']@K,z['ph'])@T.T; S=rot(z['S']@K,z['ph'])@T.T; L=lcv(O,S,Ce,A,B,C,N,.1)[0]; L0=sum(lcv(O,S,Ce[i:i+1],A[i:i+1],B[i:i+1],C[i:i+1],N,.1)[0] for i in (0,1)); return L,L0,O,S
def free(n): return [q for q in pickle.load(open(f'F:/Lopside/referee/tess/{MOD[n][1]}.pkl','rb')) if q[0]<0][0][1]
