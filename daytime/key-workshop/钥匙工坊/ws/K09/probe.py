"""Least-factor positive excess. 100 fixed checks beyond the pilot panel."""
import k09 as K
import band
import csv
import numpy as np
from scipy.integrate import solve_ivp
from math import isqrt, log, prod

def buchstab(tol):
    f=[None, lambda t:1/t]
    for i in range(2,8):
        sol=solve_ivp(lambda t,y: [f[-1](t-1)], (i,i+1), [i*f[-1](i)],
                      rtol=tol,atol=tol/10,dense_output=True)
        assert sol.success
        f.append(lambda t,g=sol.sol:g(t)[0]/t)
    def omega(t):
        a=np.empty_like(t,dtype=float)
        assert np.all((1<=t)&(t<=7))
        for i in range(1,8):
            idx=(t>=i)&(t<i+1)
            if idx.any():
                a[idx]=f[i](t[idx])
        return a
    return omega

def main():
    new=[10000000+2*i for i in range(100)]
    N=max(new)
    prime,p,om=K.tables(N)
    least=np.zeros(N+1,np.int32)
    for r in p[p<=isqrt(N)][::-1]:
        least[r*r::r]=r
    twin=2*np.prod(1-1/(p[1:].astype(float)-1)**2)
    omega=buchstab(1e-12)
    check=buchstab(1e-9)
    grid=np.linspace(1,7,6001)
    print('ODE check',np.max(abs(check(grid)-omega(grid))))
    with open('probe.csv','w',encoding='utf-8',newline='') as g:
        out=csv.writer(g)
        out.writerow('n,set,model,H_approx,baseline,Y_over_H,excess_raw,blocked_cost,excess_test,rho,C4_frac,integer_pass,raw_to_024,raw_to_third,raw_to_040,raw_to_0498'.split(','))
        for n in K.targets+new:
            pp,uu,c,h=K.sample(n,prime,p,om)
            H=twin*prod((j-1)/(j-2) for j in pp[(pp>2)&(n%pp==0)])*n/log(n)**2
            r=p[(p>K.root(n,8))&(p<=band.upper(n))]
            w=1+(r>K.root(n**6,25))/8.
            u=np.log(r)/log(n)
            base=omega(1/u-1)/u/r
            for ps,k,C in [(pp,1,c),(uu,2,h)]:
                counts=K.certificate(C,k==2)
                m=n-ps
                hst=k*np.bincount(least[m[m>K.root(n**19,25)]],minlength=isqrt(n)+1)
                assert hst[0]==C[0]
                loss=(9/8)*C[0]/H if k==2 else 0
                excess=w*np.maximum(hst[r]/H-base,0)
                x=np.sum(excess)
                bounds=[.125,.24,1/3,.4,.498]
                bins=[np.sum(excess[(u>lo)&(u<=hi)]) for lo,hi in zip(bounds,bounds[1:])]
                assert abs(sum(bins)-x)<1e-10
                out.writerow([n,'pilot' if n in K.targets else 'check','P' if k==1 else 'U*',
                              H,np.sum(w*base),np.sum(w*hst[r])/H+loss,x,loss,x+loss,*counts[-3:],*bins])
    data=list(csv.DictReader(open('probe.csv',encoding='utf-8')))
    for panel in ('pilot','check'):
        for model in ('P','U*'):
            a=[r for r in data if r['set']==panel and r['model']==model]
            print(panel,model)
            for field in ('excess_raw','excess_test','rho','C4_frac','integer_pass'):
                vals=[float(r[field]) for r in a]
                print(field,min(vals),max(vals),a[np.argmax(vals)]['n'],sum(v<=.25 for v in vals),sum(v<=.375 for v in vals))

if __name__=='__main__':
    main()
