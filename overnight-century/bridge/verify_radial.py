"""B8 径向平方及小标签权的有理核验。浮点输出仅用于阅读。"""
from fractions import Fraction as F
from math import factorial as fac,comb,prod,isqrt
import verify_small_layers as b
pi_lo=F(314159,100000)
pi_hi=F(314160,100000)
ln2lo=F(693147,10**6)
ln2hi=b.log_up(2)
def up_sqrt(v,N=10**12):
    return F(1+isqrt(v.numerator*N*N//v.denominator),N)
def sinlo(z):
    x=z*pi_lo
    y=z*pi_hi
    return x-y**3/6+x**5/120-y**7/5040
def beta_sum(r,j,M=30):
    g=F(2*r,j)
    z=sum(F(comb(k+r,r)*fac(j))*g**j/prod(2*k+1+i*g for i in range(j+1)) for k in range(M))
    # binom(k+r,r) <= (k*(1+r/M))**r/r! and sum_{k>=M} k**(r-j-1) <= ...
    return z+(1+F(r,M))**r/fac(r)*fac(j)*g**j/2**(j+1)/((j-r)*(M-1)**(j-r))
def support(j):
    g=F(4,j)
    c=6*sinlo(g)/(pi_hi*(1-g)*(2-g)*(3-g))
    half=F(1,16)*sum((g*ln2lo)**i/fac(i) for i in range(5))
    integ=half*sum(prod(1-g+i for i in range(k))/(fac(k)*2**k*(4-g+k)) for k in range(5))
    assert 0<j*c*integ<1
    return 1-j*c*integ
def radial(r,j):
    g=F(2*r,j)
    assert g<1
    S=4*(2**r*fac(r))**2/(pi_lo**2*fac(j)**2*fac(2*r-1))*(pi_hi/(g*sinlo(g/2)))**j*beta_sum(r,j)
    return up_sqrt(S*support(j))
t=b.tail(2)
for j in range(7,26,2):
    a=radial(2,j)
    oq=b.q(2,j)
    print("j",j,"support upper",float(support(j)),"new",float(a),"old",float(oq))
    t-=max(oq-a,0)
print("sum abs",float(t))
lower=4-2*(t+b.I_tail2_hi)
print("B8 base lower",float(lower))
def minusln(z,K=30):
    val=sum(z**i/i for i in range(1,K+1))
    return val,val+z**(K+1)/(1-z)/(K+1)

assert lower>F(37415,10**4)
u=F(5,4)
c=F(1,2)/u**2
a=(u-1)*c/(1-c)
E=1+a*a*(1/c-1)
y0=c/4
assert (u,c,a,E,y0)==(F(5,4),F(8,25),F(2,17),F(35,34),F(2,25))
def check(d):
    assert 0<d<y0
    cost=16*E*(d/2+minusln(2*d)[1]/4)
    err1=8*y0*y0/3/(1-y0)
    err2=32/(1-2*y0)*(y0*y0/6-d*d/2+d**3/(3*y0))
    loss=cost+err1+err2
    indep_full=2+4*ln2hi-pi_lo**2/6
    indep_away=indep_full-4*d-8*(d*ln2lo-d+(1-2*d)/2*minusln(2*d)[0])-4*d*d*(1-2*d)
    print("d",d,"cost square",float(cost),"residual",float(err1),float(err2),"loss",float(loss))
    print("B8 lower",float(lower-loss),"expected upper",float(indep_away),"slack",float(lower-loss-indep_away))
    return lower-loss,indep_away
for k in [20,16,15,14]:
    ll,ee=check(F(1,k))
    if k==16:
        assert ll>F(26535,10000) and ee<F(25501,10000)
    if k==14:
        assert ll>F(24987,10000) and ee<F(24713,10000)
