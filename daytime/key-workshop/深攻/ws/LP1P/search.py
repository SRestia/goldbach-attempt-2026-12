from collections import Counter
import math as M
import numpy as np
N=2**24
L=M.log(N)
def data():
    f=np.zeros(N//2,np.int32)
    for p in range(M.isqrt(N)|1,2,-2):
        f[p*p//2::p]=p
    m=np.arange(3,N//2,2,dtype=np.int32)
    p=f[m//2]
    u=f[(N-m)//2]
    idx=(p>=29)&(u>=29)
    m,p,u=m[idx],p[idx],u[idx]
    def get(t):
        a=[]
        while t>1:
            l=f[t//2] or t
            if a and a[-1]==l: return ()
            a.append(int(l))
            t//=l
        return tuple(a)
    out=[]
    for x in m.tolist():
        a,b=get(x),get(N-x)
        if a and b:out.append((x,a,b))
    return out
if __name__=='__main__':
    E=data()
    print(len(E),Counter((len(a),len(b)) for _,a,b in E))
    for k in (2,3,4):
        sub=[(x,a,b) for x,a,b in E if len(a)==k and a[0]<=75 and any(243<=p<=1278 for p in a)]
        print(k,len(sub),Counter(a[0] for _,a,b in sub),Counter(len(b) for _,a,b in sub))
        print(Counter(tuple(i.bit_length() for i in a) for _,a,b in sub).most_common(18))
