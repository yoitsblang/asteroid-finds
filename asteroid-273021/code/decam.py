"""Read DECam tile-compressed pictures without extra packages, find the CCD with the target, cut it out."""
import numpy as np,numba as nb,zlib,sys
def hdr(f):
    H={}
    while True:
        b=f.read(2880).decode('ascii','replace')
        if len(b)<2880: return None
        for i in range(0,2880,80):
            c=b[i:i+80]
            if c.startswith('END'+' '*10): return H
            if c[8:10]=='= ':
                v=c[10:].strip()
                if v.startswith("'"): v=v[1:].split("'")[0].strip()
                else:
                    v=v.split('/')[0].strip()
                    try: v=int(v)
                    except ValueError:
                        try: v=float(v)
                        except ValueError: pass
                H[c[:8].strip()]=v
@nb.njit(cache=True)
def rice(b,nx,out,nblock=32):
    last=np.int64(0)
    for i in range(4): last=(last<<8)|b[i]
    if last>=2**31: last-=2**32
    p=4; buf=np.uint64(0); nb_=0; i=0
    def dummy(): pass
    bitpos=32; n=len(b)*8
    def_=0
    def_ += 0
    while i<nx:
        v=0
        for _ in range(5): v=(v<<1)|((b[bitpos>>3]>>(7-(bitpos&7)))&1); bitpos+=1
        fs=v-1; e=min(i+nblock,nx)
        if fs<0:
            for k in range(i,e): out[k]=last
        elif fs==25:
            for k in range(i,e):
                d=np.int64(0)
                for _ in range(32): d=(d<<1)|((b[bitpos>>3]>>(7-(bitpos&7)))&1); bitpos+=1
                d=-(d>>1)-1 if d&1 else d>>1; last+=d; out[k]=last
        else:
            for k in range(i,e):
                z=0
                while not (b[bitpos>>3]>>(7-(bitpos&7)))&1: z+=1; bitpos+=1
                bitpos+=1; d=np.int64(z)
                for _ in range(fs): d=(d<<1)|((b[bitpos>>3]>>(7-(bitpos&7)))&1); bitpos+=1
                d=-(d>>1)-1 if d&1 else d>>1; last+=d; out[k]=last
        i=e
def rnd():
    r=np.empty(10000); s=1.
    for i in range(10000): s=(16807.*s)%2147483647.; r[i]=s/2147483647.
    return r
RND=rnd()
def image(f,H,pos):
    nx,ny=H['ZNAXIS1'],H['ZNAXIS2']; w=H['NAXIS1']; f.seek(pos); T=f.read(w*H['NAXIS2']); f.seek(pos+H.get('THEAP',w*H['NAXIS2'])); heap=f.read(H['PCOUNT']); c={}; o=0
    for k in range(1,H['TFIELDS']+1):
        t=H[f'TFORM{k}']; c[H[f'TTYPE{k}']]=(o,t); o+=16 if 'Q' in t else 8 if ('P' in t or 'D' in t) else 4
    out=np.empty((ny,nx),np.float32); tmp=np.empty(nx,np.int64); sd=int(H.get('ZDITHER0',0))
    for r in range(ny):
        row=T[r*w:(r+1)*w]; q=c['COMPRESSED_DATA'][0]; big='Q' in c['COMPRESSED_DATA'][1]; n,off=np.frombuffer(row[q:q+(16 if big else 8)],'>i8' if big else '>i4')
        if n==0:
            q=c['GZIP_COMPRESSED_DATA'][0]; big='Q' in c['GZIP_COMPRESSED_DATA'][1]; n,off=np.frombuffer(row[q:q+(16 if big else 8)],'>i8' if big else '>i4'); d=zlib.decompress(heap[off:off+n],31); out[r]=np.frombuffer(d,'>f4')[:nx]; continue
        rice(np.frombuffer(heap[off:off+n],np.uint8),nx,tmp); zs=np.frombuffer(row[c['ZSCALE'][0]:c['ZSCALE'][0]+8],'>f8')[0] if 'ZSCALE' in c else H.get('ZSCALE',1.); zz=np.frombuffer(row[c['ZZERO'][0]:c['ZZERO'][0]+8],'>f8')[0] if 'ZZERO' in c else H.get('ZZERO',0.)
        if 'DITHER' in str(H.get('ZQUANTIZ','')):
            i0=(r+sd-1)%10000; j=int(RND[i0]*500); ix=np.empty(nx,int); k=0
            while k<nx:
                m=min(nx-k,10000-j); ix[k:k+m]=np.arange(j,j+m); k+=m
                if k<nx: i0=(i0+1)%10000; j=int(RND[i0]*500)
            v=(tmp-RND[ix]+.5)*zs+zz
        else: v=tmp*zs+zz
        v=np.where(tmp==-2147483647,np.nan,v); out[r]=v
    return out
def tpv(H,x,y):
    out=[]
    for a,(u,v) in ((1,(x,y)),(2,(y,x))):
        P=lambda k,d=0.: H.get(f'PV{a}_{k}',d); r=np.hypot(u,v); out.append(P(0)+P(1,1.)*u+P(2)*v+P(3)*r+P(4)*u*u+P(5)*u*v+P(6)*v*v+P(7)*u**3+P(8)*u*u*v+P(9)*u*v*v+P(10)*v**3)
    return np.array(out)
def pixel(H,ra,dec):
    a0,d0,a,d=np.radians([H['CRVAL1'],H['CRVAL2'],ra,dec]); c=np.sin(d0)*np.sin(d)+np.cos(d0)*np.cos(d)*np.cos(a-a0); w=np.degrees([np.cos(d)*np.sin(a-a0)/c,(np.cos(d0)*np.sin(d)-np.sin(d0)*np.cos(d)*np.cos(a-a0))/c]); u=w.copy()
    for _ in range(30): u=u+(w-tpv(H,*u))
    M=np.array([[H['CD1_1'],H['CD1_2']],[H['CD2_1'],H['CD2_2']]]); p=np.linalg.solve(M,u); return p[0]+H['CRPIX1']-1,p[1]+H['CRPIX2']-1,M
def find(fn,ra,dec):
    f=open(fn,'rb'); H0=hdr(f); 
    while True:
        H=hdr(f)
        if H is None: return None
        pos=f.tell()
        if H.get('ZIMAGE') or 'ZNAXIS1' in H:
            X,Y,M=pixel(H,ra,dec)
            if -200<X<H['ZNAXIS1']+200 and -200<Y<H['ZNAXIS2']+200: print('CCD',H.get('EXTNAME'),H.get('CCDNUM'),'pixel %.1f %.1f of %d %d'%(X,Y,H['ZNAXIS1'],H['ZNAXIS2']))
            if 0<=X<H['ZNAXIS1'] and 0<=Y<H['ZNAXIS2']: return H0,H,image(f,H,pos),X,Y,M
        sz=H['NAXIS1']*H.get('NAXIS2',1)*abs(H['BITPIX'])//8+H.get('PCOUNT',0) if H.get('NAXIS',0)>=2 else 0; f.seek(pos+(sz+2879)//2880*2880)
