"""Measurements as unit vectors in the BCRS with two directions on the sky each. Gaia: one along-scan number per transit. Rubin (X05): two numbers per picture."""
import numpy as np,json,glob,os,csv; from lmodel import *
LB=1.550519768e-8; MAS=np.pi/180/3.6e6; ARC=MAS*1000
def tcb2tdb(jd): return jd-LB*(jd-2443144.5003725)-6.55e-5/86400
def unit(ra,de): a,d=np.radians(ra),np.radians(de); return np.stack([np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)],-1),np.stack([-np.sin(a),np.cos(a),0*a],-1),np.stack([-np.sin(d)*np.cos(a),-np.sin(d)*np.sin(a),np.cos(d)],-1)
_G={}
def gaia_all(tag='k'):
    """number -> rows; loads the finished files"""
    for f in sorted(glob.glob(f'F:/Masses/gaia/{tag}[0-9][0-9][0-9].npy')):
        if f in _G: continue
        a=np.load(f); t=np.load(f.replace('.npy','_t.npy')); o=np.lexsort((a[:,1],a[:,0])); a,t=a[o],t[o]; u,s=np.unique(a[:,0],return_index=True); _G[f]={int(n):(a[b:e],t[b:e]) for n,b,e in zip(u,s,np.r_[s[1:],len(a)])}
    D={}; [D.update(v) for v in _G.values()]; return D
def gaia(rows,tid,useres=False):
    """one along-scan measurement per transit. Columns as in getgaia.py: 0 n,1 epoch,2 ra,3 dec,4 5 6 random errors,7 8 9 systematic,10 angle,11-13 Gaia,14-16 velocity,17 g,18 phase,19 al residual,20 rejected,21 outcome"""
    out=[]
    for tr in np.unique(tid):
        q=rows[(tid==tr)]; q=q[(q[:,20]!=1)&np.isfinite(q[:,2])&np.isfinite(q[:,4])]
        if len(q)<1: continue
        pa=np.radians(q[:,10]); s,c=np.sin(pa),np.cos(pa); vr=(s*q[:,4])**2+(c*q[:,5])**2+2*s*c*q[:,6]*q[:,4]*q[:,5]; vs=(s*q[:,7])**2+(c*q[:,8])**2+2*s*c*q[:,9]*q[:,7]*q[:,8]; out.append((q,vr,vs))
    return out
def earthrot(jd_ut1,jd_tt):
    """ITRS to GCRS, good to about 10 metres: precession (IAU 2006 zeta z theta), two largest nutation terms, sidereal time"""
    T=(jd_tt-2451545)/36525; a=np.pi/180/3600; ze=(2.650545+2306.083227*T+.2988499*T*T)*a; z=(-2.650545+2306.077181*T+1.0927348*T*T)*a; th=(2004.191903*T-.4294934*T*T)*a; e0=(84381.406-46.836769*T)*a
    Om=np.radians(125.04452-1934.136261*T); L=np.radians(280.4665+36000.7698*T); Lm=np.radians(218.3165+481267.8813*T); dp=(-17.2064*np.sin(Om)-1.3171*np.sin(2*L)-.2276*np.sin(2*Lm)+.2075*np.sin(2*Om))*a; de=(9.2052*np.cos(Om)+.5730*np.cos(2*L)+.0978*np.cos(2*Lm)-.0897*np.cos(2*Om))*a
    R1=lambda x:np.array([[1,0,0],[0,np.cos(x),np.sin(x)],[0,-np.sin(x),np.cos(x)]]); R3=lambda x:np.array([[np.cos(x),np.sin(x),0],[-np.sin(x),np.cos(x),0],[0,0,1]]); R2=lambda x:np.array([[np.cos(x),0,-np.sin(x)],[0,1,0],[np.sin(x),0,np.cos(x)]])
    PN=R1(-e0-de)@R3(-dp)@R1(e0)@R3(-z)@R2(th)@R3(-ze); era=2*np.pi*(.7790572732640+1.00273781191135448*(jd_ut1-2451545)); gm=era+(.014506+4612.156534*T+1.3915817*T*T)*a; g=gm+dp*np.cos(e0)+(.00264*np.sin(Om)+.000063*np.sin(2*Om))*a; return (R3(g)@PN).T
import sys; sys.path.insert(0,'F:/AsteroidPairs/tools'); from fit import codes,dt_tt
CO=codes(); from datetime import datetime
def jdutc(s): d=datetime.fromisoformat(s.replace('Z','+00:00')); return d.timestamp()/86400+2440587.5
def ground(L,stn=('X05',),dut=.05):
    o=[]
    for q in L:
        if q[9] not in stn or q[8] is None: continue
        j=jdutc(q[0]); tt=j+dt_tt(j); lo,rc,rs=CO[q[9]]; l=np.radians(lo); r=earthrot(j+dut/86400,tt)@np.array([rc*np.cos(l),rc*np.sin(l),rs])*6378.137/AU; P,V=pl(tt); o.append((tt,float(q[1]),float(q[2]),*(P[3]+r),float(q[3] or .1)*1000,float(q[4] or .1)*1000,q[7] or '',q[9]))
    return o
def deflect(u,E,D,k=1.):
    """light bending by the Sun for a body at distance D from the observer at E (heliocentric): shift of the direction u, finite distance; and for a star"""
    e=np.linalg.norm(E); eh=E/e; Q=E+D*u; qh=Q/np.linalg.norm(Q); g1=2*GMP[0]/(C2*e); f=lambda q:g1/(1+q@eh)*((u@q)*eh-(eh@u)*q); return f(qh),f(u)
