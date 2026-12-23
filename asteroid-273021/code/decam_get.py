"""Fetch only the chip we need from a public DECam picture and cut out the asteroid. usage: decam_get.py N MD5 MJD EXPTIME label"""
import sys; sys.path.insert(0,'F:/AsteroidPairs/comet'); from decam import *; import urllib.request,urllib.parse,json,os
n,m,mjd,ex,lab=sys.argv[1],sys.argv[2],float(sys.argv[3]),float(sys.argv[4]),sys.argv[5]
q={'format':'text','COMMAND':f"'{n};'",'OBJ_DATA':'NO','MAKE_EPHEM':'YES','EPHEM_TYPE':'OBSERVER','CENTER':"'W84'",'TLIST':"'%.6f'"%(mjd+ex/2/86400+2400000.5),'QUANTITIES':"'1,3,9,27'",'ANG_FORMAT':'DEG','CSV_FORMAT':'YES'}
s=urllib.request.urlopen('https://ssd.jpl.nasa.gov/api/horizons.api?'+urllib.parse.urlencode(q),timeout=60).read().decode().split('$$SOE')[1].split('$$EOE')[0].split(','); ra,dec=float(s[3]),float(s[4]); print(lab,s[0].strip(),'ra dec',ra,dec,'motion "/h',s[5].strip(),s[6].strip(),'V',s[7].strip(),'antisun',s[9].strip(),'behind',s[10].strip(),flush=True)
J=json.loads(urllib.request.urlopen(f'https://astroarchive.noirlab.edu/api/header/{m}/?format=json',timeout=90).read()); c=[]
for i,H in enumerate(J):
    if 'CD1_1' not in H or 'CRVAL1' not in H: continue
    X,Y,_=pixel(H,ra,dec); c.append((max(abs(X-1023),abs(Y-2047)/2),i,H.get('EXTNAME'),X,Y))
c.sort(); print(c[:3]); i=c[0][1]; f=f'F:/AsteroidPairs/comet/img/dc_{n}_{lab}.fz'
if not os.path.exists(f):
    r=urllib.request.urlopen(f'https://astroarchive.noirlab.edu/api/retrieve/{m}/?hdus=0,{i}',timeout=600); open(f,'wb').write(r.read())
print(os.path.getsize(f)/1e6,'MB'); print('LOOK',f,ra,dec)
