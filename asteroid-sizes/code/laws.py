import numpy as np
def disc(alpha,law,N=700,ax=None):
    """light centre toward the Sun in units of the radius (projected on the sky), sphere"""
    g=(np.arange(N)+.5)/N*2-1; x,y=np.meshgrid(g,g); r2=x*x+y*y; ok=r2<1; mu=np.sqrt(np.where(ok,1-r2,0)); m0=x*np.sin(alpha)+mu*np.cos(alpha); ok&=m0>0; I=np.where(ok,law(np.where(ok,m0,1),np.where(ok,mu,1),alpha),0); return (I*x).sum()/I.sum()
LAM=lambda m0,m,a:m0; LS=lambda m0,m,a:m0/(m0+m); KA=lambda c:(lambda m0,m,a:m0/(m0+m)+c*m0)
def H(w): g=np.sqrt(1-w); return lambda x:(1+2*x)/(1+2*x*g)
def hap(w): h=H(w); return lambda m0,m,a:m0/(m0+m)*(1+h(m0)*h(m)-1)   # Chandrasekhar isotropic scattering, no roughness
if __name__=='__main__':
    al=np.radians([2,5,11.5,14.5,17,19,21,23.5,27]); L=[disc(a,LAM) for a in al]; f=[3*np.pi/16*np.sin(a)*(1+np.cos(a))/(np.sin(a)+(np.pi-a)*np.cos(a)) for a in al]; print('check Lambert',np.round(np.array(L)/f,4)); print('phase      ',' '.join('%6.1f'%np.degrees(a) for a in al)); 
    for nme,l in (('Lommel-Seel.',LS),('LS+0.1 Lam',KA(.1)),('LS+0.5 Lam',KA(.5)),('multiple w=.2',hap(.2)),('multiple w=.5',hap(.5)),('multiple w=.8',hap(.8))): print('%-13s'%nme,' '.join('%6.3f'%(disc(a,l)/q) for a,q in zip(al,f)))
    print('measured                      0.832  0.889  0.867  0.829  0.823  0.834  0.754')
