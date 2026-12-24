"""for each secure object: put a real pair (density 2, its P, pole, size) through a Gaia-like centre fit; what would a circle leave behind, against what it did leave"""
from ref import *
import re
src=open('resolved.py').read(); SG=43.; exec(src[src.index('def meas'):src.index('for n_ in ks')])
sec=json.load(open('sec.json')); d={x['n']:x for q in('ps1','ps2') for x in json.load(open('F:/Moons/%s_cv.json'%q))}; R=load(sec); S0s=S0; o=[]
for n in sec:
    r=R[n]; D,U,y,V,t=prep(r,'his'); P=d[n]['P']; p=np.array(d[n]['pole']); p/=np.linalg.norm(p); T=np.ptp(t); b=(0,)
    for f in 1/P+np.arange(-3,4)*.05/T:
        z=circ(U,y,V,t,f,p)
        if z[0]>b[0]: b=(z[0],f)
    dr,f,p=refine(U,y,V,t,b[1],p,T); _,Rr,e,x,X=circ(U,y,V,t,f,p); left=(e@e)/(len(y)-12); A=r[:,19:22]*r[:,4][:,None]; s=np.sqrt((A**2).sum(1)/(V**2).sum(1)); a1,b1=frame(p); un=x[0]/Rr*((A@a1)*np.cos(2*np.pi*f*t)+(A@b1)*np.sin(2*np.pi*f*t))+x[1]/Rr*((A@b1)*np.cos(2*np.pi*f*t)-(A@a1)*np.sin(2*np.pi*f*t))  # mas per km along scan of the separation direction
    best=None
    for q in np.linspace(.15,1,35):
        d1=D/np.sqrt(1+q*q); a=(6.674e-11*2e12*np.pi/6*d1**3*(1+q**3)*(86400/f)**2/39.478)**(1/3)/1e3; L=q*q/(1+q*q); M=q**3/(1+q**3)
        for sg in (1,-1):
            al=sg*un*a; z=meas(-M*al,(1-M)*al,L)/s; e2=y-(z-U@(U.T@z)); w=(z-U@(U.T@z)); xx=np.linalg.lstsq(X,w,rcond=None)[0]; nl=((w-X@xx)**2).sum()/(len(y)-12); c=(e2@e2)/(len(y)-10)
            if best is None or c<best[0]: best=(c,q,sg,a*np.median(r[:,4]),nl,np.percentile(abs(al),90))
    o.append((n,P,D,n in S0,left,Rr/amax(D,P)[0],*best))
o=np.array(o,float); np.save('resreal.npy',o); print('secure: true separation at density 2 (mas, median distance): quantiles',np.percentile(o[:,9],[10,25,50,75,90]).round(),'over 40: %d, over 60: %d, over 80: %d of %d'%((o[:,9]>40).sum(),(o[:,9]>60).sum(),(o[:,9]>80).sum(),len(o)))
print('n P D sized | left with circle | R/greatest | best LSF pair: left, q, sign, sep mas, non-circle part it predicts, 90% along-scan sep')
for x in o[np.argsort(-o[:,9])]: print('%6d %7.2f %5.1f %d | %.2f | %.2f | %.2f q %.2f %+d %4.0f nl %.2f al90 %.0f'%tuple(x))
