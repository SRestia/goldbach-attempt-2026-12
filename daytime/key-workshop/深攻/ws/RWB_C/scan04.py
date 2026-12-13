from scan03 import four,njit,np,math
put=four['put']
@njit
def actual(n,mu,pos,v,lg):
    a=np.zeros((2,128))
    for x in range(2,n//2+1):
        y=n-x
        for i in range(pos[x],pos[x+1]):
            b=v[i]
            mb=mu[b]*(1+(x!=y))
            for k in range(pos[y],pos[y+1]):
                c=v[k]
                u=lg[b]+lg[c]
                s=mb*mu[c]
                put(a,u,s)
    return a[0]
def series(seq,H):
    nmax=max(seq)
    mu,pr,lam=four['sieve'](nmax)
    pos,v=four['divisor_list'](mu)
    lg=np.log2(np.arange(nmax+1).clip(1))
    rows=[]
    for n in seq:
        J=(n**4).bit_length()+2
        a=actual(n,mu,pos,v,lg)[:J+1]
        b,err,K=four['reference'](n,J,mu,n*n,pr[:n+1],lg,H)
        P=(a-b).cumsum()
        G=np.dot(lam[2:n-1],lam[n-2:1:-1])
        rec=K*lam[2:n-1].sum()**2/(n-3)-math.log(2)**2*(P@np.arange(J+1))
        assert abs(rec-G)<.002
        P[:int(.6*lg[n])+1]=0
        j=np.argmax(abs(P))
        r=abs(P[j])/K
        rows.append((n,j,P[j],K,r/n**.8,r*math.log(n)**2/n/.08,err/K/n**.8,err/K*math.log(n)**2/n/.08))
    return np.array(rows)
def scan(seq,grid=512):
    a=series(seq,grid)
    m=(a[:,4:6]-a[:,6:]).max(0)
    keep=(a[:,4:6]+a[:,6:]>=m).any(1)
    print('group',seq[0],seq[-1],len(seq),'max errors',a[:,6:].max(0),'refine',keep.sum(),flush=True)
    b=series(a[keep,0].astype(int).tolist(),8192)
    for k in (4,5):
        i=b[:,k].argmax()
        print('top04',k,b[i].tolist(),'runner upper',np.max(np.delete(b[:,k]+b[:,k+2],i),initial=0.),flush=True)
if __name__=='__main__':
    scan(range(65536,69632,2))
    scan(range(1000000,1000128,2))
    scan([30030*k for k in range(34,101)]+[4194304,5105100,6291456,9699690],1024)
