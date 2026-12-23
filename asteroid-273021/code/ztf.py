"""Public ZTF pictures of a moving asteroid. usage: ztf.py N FROM TO -> img/ztf_N.pkl list of cutouts"""
from wedge import *; import urllib.parse,pickle
def eph(n,a,b,step,c='I41'):
    q={'format':'text','COMMAND':f"'{n};'",'OBJ_DATA':'NO','MAKE_EPHEM':'YES','EPHEM_TYPE':'OBSERVER','CENTER':f"'{c}'",'START_TIME':f"'{a}'",'STOP_TIME':f"'{b}'",'STEP_SIZE':f"'{step}'",'QUANTITIES':"'1,9,27'",'ANG_FORMAT':'DEG','CSV_FORMAT':'YES','CAL_FORMAT':'JD'}
    for k in range(12):
        try: s=urllib.request.urlopen('https://ssd.jpl.nasa.gov/api/horizons.api?'+urllib.parse.urlencode(q),timeout=90).read().decode(); break
        except Exception: time.sleep(3+2*k)
    o=[]
    for l in s.split('$$SOE')[1].split('$$EOE')[0].strip().split('\n'): c=[x.strip() for x in l.split(',')]; o.append([float(c[0]),float(c[3]),float(c[4]),float(c[5]),float(c[7]),float(c[8])])
    return np.array(o)
def day_(e0,e1):
    """pictures between two ephemeris rows"""
    ra,de=(e0[1]+e1[1])/2,(e0[2]+e1[2])/2; u='https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci?'+urllib.parse.urlencode({'POS':f'{ra:.5f},{de:.5f}','WHERE':f'obsjd>{e0[0]} AND obsjd<={e1[0]}','ct':'csv','COLUMNS':'field,ccdid,qid,filtercode,imgtypecode,filefracday,obsjd,exptime,seeing,maglimit,infobits'})
    for k in range(3):
        try: s=urllib.request.urlopen(u,timeout=60).read().decode().strip().split('\n'); break
        except Exception as ex: time.sleep(3); s=['']
    h=s[0].split(','); return [dict(zip(h,l.split(','))) for l in s[1:]]
def grab(n,x,E):
    j=float(x['obsjd'])+float(x['exptime'])/2/86400; ra,de,V,ps,pv=(np.interp(j,E[:,0],E[:,k]) for k in (1,2,3,4,5)); d=x['filefracday']; f=f"F:/AsteroidPairs/comet/img/ztf_{n}_{d}_{x['ccdid']}_{x['qid']}.fits"; b=f"https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/{d[:4]}/{d[4:8]}/{d[8:]}/ztf_{d}_{int(x['field']):06d}_{x['filtercode']}_c{int(x['ccdid']):02d}_o_q{x['qid']}_sciimg.fits?center={ra:.5f},{de:.5f}&size=8arcmin&gzip=false"
    if not os.path.exists(f):
        for k in range(3):
            try: open(f,'wb').write(urllib.request.urlopen(b,timeout=90).read()); break
            except Exception as ex: err=ex; time.sleep(2)
        else: print('failed',d,repr(err)[:80]); return None
    return dict(f=f,jd=j,ra=ra,dec=de,V=V,sangle=(ps)%360,vangle=(pv)%360,filt=x['filtercode'],seeing=float(x['seeing']),lim=float(x['maglimit']),bits=x['infobits'])
if __name__=='__main__':
    n,a,b=sys.argv[1:4]; E=eph(n,a,b,'1d')
    with cf.ThreadPoolExecutor(3) as p: Q=list(p.map(lambda k:day_(E[k],E[k+1]),range(len(E)-1)))
    Q=[x for q in Q for x in q]; print('pictures',len(Q)); F_=eph(n,a,b,'1h')
    with cf.ThreadPoolExecutor(3) as p: O=[o for o in p.map(lambda x:grab(n,x,F_),Q) if o]
    pickle.dump(O,open(f'img/ztf_{n}_{a}.pkl','wb'))
    for o in O:
        H,A=fits(open(o['f'],'rb').read())
        if A is None: print(o['jd'],'none'); continue
        X,Y,M=pix(H,o['ra'],o['dec']); bg=np.median(A); sd=1.4826*np.median(abs(A-bg)); w=A[max(0,int(Y)-3):int(Y)+4,max(0,int(X)-3):int(X)+4]; print('%.4f %s seeing %.1f limit %.1f V %.1f'%(o['jd'],o['filt'],o['seeing'],o['lim'],o['V']),A.shape,'%.1f %.1f'%(X,Y),'peak %.1f sigma'%((w.max()-bg)/sd if w.size else -1),o['bits'])
