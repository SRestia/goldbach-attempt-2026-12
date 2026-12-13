from scan import *

@njit
def test(n,S,sp,mu):
    np.random.seed(n)
    L=log(n);z=exp(.35*L**.8)
    mass=np.zeros((int(z*z)+1,2))
    st=np.zeros((5,5))
    raw=np.zeros(4)
    cnt=0
    for step in range(2):
        for p in range(2,n//2):
            if sp[p]:continue
            r=n-p
            if not mu[r] or not rough(r,z,sp):continue
            k=int(sp[r])
            u=.5*mu[r]
            s=0.;eps=0.
            side=-1
            if n<=12*p and 6*p<=n:side=0
            if n<=3*p and 12*p<=5*n:side=1
            if side>=0 and k and k<=z*z and rough(r//k,z*z,sp):
                a=.5-log(k)/log(r)
                if a<=.01:a=0.
                elif a<.02:
                    t=(a-.01)*100
                    a*=exp(-1/t)/(exp(-1/t)+exp(-1/(1-t)))
                c=min(.25,.8*a)
                if step==0:
                    mass[k,side]+=c*log(p)
                    continue
                if mass[k,side]>0 and mass[k,1-side]>0:
                    s=(1-2*side)*c*min(mass[k,0],mass[k,1])/mass[k,side]
                    eps=2*np.random.randint(2)-1
                    cnt+=1
            if step==0:continue
            b=-log(p)*log(n/p)*(n/p)**.25/n
            update(st,0,p,b*u)
            update(st,1,p,b*(1+.5*eps)*(u+eps*s))
            update(st,2,p,b*(1+.5*eps)*(u-eps*s))
            update(st,3,p,b*.5*s)
            update(st,4,p,b*s*(.5+eps))
            raw[0]+=log(p)*u
            raw[1]+=log(p)*(1+.5*eps)*(u+eps*s)
            raw[2]+=log(p)*(1+.5*eps)*(u-eps*s)
            raw[3]+=log(p)*.5*s
    return cnt,norms(st)*L/S,raw*(2*L/(S*n))

if __name__=='__main__':
    with open('scan.csv') as inp:
        data=[a for a in csv.DictReader(inp) if a['group'] in ('pow2','prim19') or int(a['N']) in (1000682,1000852,1001458,1021020)]
    sp,mu=sieve(max(int(a['N']) for a in data))
    with open('shadow.csv','w',newline='') as out:
        wr=csv.writer(out)
        wr.writerow('N edges prime plus minus expected_shift half_difference B0_M Bplus_M Bminus_M balance'.split())
        for a in data:
            n=int(a['N']);cnt,b,r=test(n,float(a['S']),sp,mu)
            assert abs(b[0]-float(a['prime']))<1e-9 and abs(r[-1])<1e-10
            wr.writerow([n,cnt,*b,*r])
