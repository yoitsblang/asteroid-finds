"""mean directions to Earth(TESS) and Sun in the body equator frame, for each published pole model"""
import sys,json,urllib.parse,urllib.request,numpy as np,pickle; sys.path.insert(0,'F:/Lopside/referee'); from ref import *
def vec(n,cen,jd):
    q={'format':'json','COMMAND':f"'{n};'",'CENTER':f"'{cen}'",'EPHEM_TYPE':'VECTORS','REF_PLANE':"'FRAME'",'START_TIME':f"'JD{jd:.4f}'",'STOP_TIME':f"'JD{jd+1:.4f}'",'STEP_SIZE':"'1d'",'VEC_TABLE':"'1'",'CSV_FORMAT':'YES','OUT_UNITS':"'AU-D'"}
    R=json.loads(urllib.request.urlopen('https://ssd.jpl.nasa.gov/api/horizons.api?'+urllib.parse.urlencode(q),timeout=60).read())['result']; l=R[R.index('$$SOE')+5:].strip().split('\n')[0].split(','); return np.array([float(z) for z in l[2:5]])
out={}
for n,jds in ((16941,{'s21':2458870.6,'s21m':2458884.2,'s21e':2458897.9,'s2':2458367.}),(6916,{'s58':2459882.7,'s58m':2459896.,'s58e':2459910.,'s90':None})):
    for nm,j in jds.items():
        if j is None: continue
        s=-vec(n,'500@10',j); o=-vec(n,'500@399',j); s/=np.linalg.norm(s); o/=np.linalg.norm(o); al=np.degrees(np.arccos(s@o)); out[(n,nm)]=(s,o); seen=set()
        for m,(txt,h,src) in models(n).items():
            sp=Spin(txt); k=(round(sp.lam),round(sp.bet))
            if k in seen: continue
            seen.add(k); S,O=s@sp.M,o@sp.M; dl=np.degrees(np.angle(np.exp(1j*(np.arctan2(S[1],S[0])-np.arctan2(O[1],O[0]))))); print(n,nm,'phase %.1f'%al,'pole',k,'latitude Earth %.1f Sun %.1f, Sun minus Earth in turn %.1f deg'%(np.degrees(np.arcsin(O[2])),np.degrees(np.arcsin(S[2])),dl))
pickle.dump(out,open('F:/Lopside/referee/tess/dirs.pkl','wb'))
