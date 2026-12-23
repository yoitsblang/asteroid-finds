"""What holds it together? Density needed if only gravity, and cohesion needed for a rubble pile (Drucker-Prager on volume-averaged stresses, Holsapple 2007), friction 40 degrees, b = c."""
import numpy as np
G=6.674e-11
def Acoef(a,b,c):
    u=np.concatenate([[0],np.logspace(-6,8,20001)]); D=np.sqrt((a*a+u)*(b*b+u)*(c*c+u)); return [a*b*c*np.trapezoid(1/((x*x+u)*D),u) for x in (a,b,c)]
def cohesion(P_h,D_km,pp,rho=2700.,phi=40.):
    """P spin, D equal-volume diameter, pp peak-to-peak amplitude (elongation a/b = 10^(0.4 pp))"""
    q=10**(.4*pp); V=(D_km*500)**3; b=(V/q)**(1/3); a=q*b; c=b; w=2*np.pi/(P_h*3600); Ax,Ay,Az=Acoef(a,b,c); g=2*np.pi*rho*rho*G; sx=(rho*w*w-g*Ax)*a*a/5; sy=(rho*w*w-g*Ay)*b*b/5; sz=-g*Az*c*c/5; I=sx+sy+sz; J=((sx-sy)**2+(sy-sz)**2+(sz-sx)**2)/6; s=2*np.sin(np.radians(phi))/(np.sqrt(3)*(3-np.sin(np.radians(phi)))); return np.sqrt(J)+s*I
def rho_gravity(P_h,pp): return (3.3/P_h)**2*10**(.4*pp)      # g/cm3, loose material at the tip stays on
def diam(H,p): return 1329/np.sqrt(p)*10**(-H/5)
if __name__=='__main__':
    print('sphere check A sum',sum(Acoef(1.,1.,1.)),'1950 DA (2.1216 h, 1.3 km, 1.7 g/cm3):',cohesion(2.1216,1.3,.1,1700.),'Pa (published 64 +12 -20)')
    print('2005 UW163 (1.29 h, .6 km, .8 mag, 2.72):',cohesion(1.29,.6,.8,2720.),'Pa (published about 200)')
    for n,P,H,pp in ((168047,.3997,17.56,.54),(196354,1.4176,16.64,.62),(142083,1.6136,16.9,.4),(162764,1.7558,16.3,.34)):
        for t,p,r in (('S',.24,2700.),('C',.06,1900.)): print(n,t,'D %.2f km'%diam(H,p),'density needed %.1f'%rho_gravity(P,pp),'cohesion %.0f Pa'%cohesion(P,diam(H,p),pp,r))
