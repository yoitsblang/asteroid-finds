from laws import *
def AK(eta):
    def f(m0,m,a):
        g=np.arctan2(m0/m-np.cos(a),np.sin(a)); cb=np.clip(m/np.cos(g),1e-6,1); return np.cos(a/2)*np.cos(np.pi/(np.pi-a)*(g-a/2))*cb**(eta*a/(np.pi-a))/np.cos(g)
    return f
MIN=lambda k0,b:(lambda m0,m,a:m0**(k0+b*np.degrees(a))*m**(k0+b*np.degrees(a)-1))
al=np.radians([11,14,17,20,23,27]); f=[3*np.pi/16*np.sin(a)*(1+np.cos(a))/(np.sin(a)+(np.pi-a)*np.cos(a)) for a in al]; print('phase         ',' '.join('%6.1f'%np.degrees(a) for a in al))
for nme,l in (('Lambert',LAM),('Lommel-Seel.',LS),('Akimov',AK(1.)),('Akimov eta .5',AK(.5)),('Minnaert .5',MIN(.5,0)),('Minnaert .5+.005a',MIN(.5,.005)),('Minnaert .55+.005a',MIN(.55,.005)),('McEwen Moon',lambda m0,m,a:(lambda L:2*L*m0/(m0+m)+(1-L)*m0)(1-.019*np.degrees(a)+2.42e-4*np.degrees(a)**2-1.46e-6*np.degrees(a)**3))): print('%-19s'%nme,' '.join('%6.3f'%(disc(a,l)/q) for a,q in zip(al,f)))
print('measured, discs under 30 mas: 14-17 deg .834+-.008  17-20 .823+-.007  20-23 .838+-.008  23-33 .832+-.011')
