"""Valeurs du tableau « Bounds of the median after n steps » et écarts maximaux."""
from mpmath import *
mp.dps=90
P=lambda x: erfc(-x/sqrt(2))/2
kap=2*erfinv(mpf(1)/2)**2; q=sqrt(kap); e=mpf(1)/2-kap; c1=24*e; c2=(q/(2*npdf(q))-1)/e
print(nstr(kap,10),nstr(c1,10),nstr(c2,10))
def suite(G,g,a,b,N):
    out=[(a,b)]
    for _ in range(N):
        A,B=G(a),G(b);h=(a*B-b*A)/(B-A);a,b=max(a,h-G(h)/g(h)),h;out.append((a,b))
    return out
def ig(u,N):
    G=lambda z:P((z-u)/sqrt(z))-exp(2*u)*P(-(z+u)/sqrt(z))-mpf(1)/2
    g=lambda z:exp(-(z-u)**2/(2*z))/sqrt(2*pi*z)
    r=lambda c:mpf(1)/2-e/(1+c*u)
    return suite(G,g,u+r(c1),u+r(c2),N)
print("IG(1,1)")
for a,b in ig(mpf(1),3): print(nstr(1/b,30),nstr(1/a,30),nstr(b/a-1,3))
def ga(p,N):
    G=lambda x:gammainc(p,0,x,regularized=True)-mpf(1)/2; g=lambda x:exp((p-1)*log(x)-x-loggamma(p))
    return suite(G,g,p-mpf(1)/3,mpf(p),N)
print("gamma 2")
for n,(a,b) in enumerate(ga(mpf(2),3)):
    ep=3*mpf(2)/(8*(3*2-1)**3); print(nstr(a,30),nstr(b,30),nstr(b/a-1,3), nstr((1+ep**(3**(n-1)))/(1-ep**(2*3**(n-1)))-1,3) if n else '')
# maximum n=0..3 sur u
mp.dps=70
M=[(0,0)]*4
for j in range(-30,31):
    u=mpf(10)**(mpf(j)/15)
    for n,(a,b) in enumerate(ig(u,3)):
        w=b/a-1
        if w>M[n][0]: M[n]=(w,u)
print([(nstr(w,4),nstr(u,3)) for w,u in M])

print("simple max",nstr(mpf(1)/2/kap,6))
