"""Run with python -B audit.py.  The two LP1P certificates are read only."""
import os
import sys
from pathlib import Path
import json
import hashlib
from collections import defaultdict
from math import prod

if not __debug__:
    raise RuntimeError("Do not disable assertions")
sys.dont_write_bytecode = True
for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[name] = "1"
here = Path(__file__).resolve().parent
src = here.parent / "LP1P"
sys.path.insert(0, str(src))
import verify as v
import controls
from verify import arb, N, log, psi, F, np, coo_matrix

def reader(name, mode="r", encoding="ascii"):
    assert name in ("certificate.json", "dual.json") and mode == "r"
    return (src / name).open("r", encoding=encoding)

v.open = controls.open = reader
assert hashlib.sha256((src / "certificate.json").read_bytes()).hexdigest() == (
    "018ea5bab4490d24b381b56ef92b61b335d55cf84ac76278c6e750a34ebbd634")
v.run()  # checks support, exact bin dependencies, singular series and original LP
controls.run()  # recomputes full support, compares dual.json, no emit flag
with reader("certificate.json") as f:
    cert = json.load(f)
with reader("dual.json") as f:
    picked = sorted(row[0] for row in json.load(f)["additional"])
assert (len(picked), picked[0], picked[-1]) == (1264, 7279, 45251)
assert 7967 in picked and 7279*7967 > 2*N
assert N**69 < (29*3770)**100 and 29*3770 < 331**2
for a,b in [(11,21),(4,7),(153,256),(3,5),(5,8),(69,100)]:
    print("nominal count",a,b,sum(q**b <= N**a for q in picked))

points = cert["points"]
removed = {tuple(k) for k,_ in cert["relations"]}
omit = {107,191,139,283,181}
omit_bins = {controls.bin64(p) for p in omit}
assert len(omit_bins) == len(omit)
entries = defaultdict(list)
cost = []
single = []
us = set()
for j,(m,_) in enumerate(points):
    a = v.factors(m)
    u,t = v.factors(N-m)
    assert 101 <= u <= 1278 and t > 3468
    R = v.bins([u,t])
    for k in omit_bins:
        assert R.get(k,0) == -int(u<331 and controls.bin64(u)==k)
    for i,y in v.bins(a).items():
        for k,z in R.items():
            if i and k and (i,k) not in removed:
                entries[("bin",i,k)].append((j,arb(y*z)))
    lm = log(m)-15
    U = log(u)
    for p in [1]+a:
        if p <= 3769:
            entries[("left",p,0)].append((j,U/8))
            entries[("left",p,1)].append((j,U/8*lm))
    if u < 331:
        us.add(u)
        if u not in omit:
            entries[("right",u,0)].append((j,arb(1)))
        entries[("right",u,1)].append((j,lm))
    band = sum((log(b) for b in a if 243<=b<=1278),arb(0))
    cost.append((1-sum(map(psi,a)))*band*U)
    if m%7279 == 0:
        single.append((j,-U))
assert len(us)==41 and omit<=us and len(single)==9
nr,nc = len(entries),len(points)
assert (nr,nc)==(1438,29794)
I,J,K,T = [],[],[],[]
for i,row in enumerate(entries.values()):
    for j,x in row:
        k=int((x*F).floor().unique_fmpz())
        assert abs(x-arb(k)/F)<arb(1)/F and abs(k)<=3*F
        I.append(i)
        J.append(j)
        K.append(k)
        T.append(float(x))
assert 10*nc*1000**2 < F**2 and nc*(3*F)**2 < 2**63
mat = coo_matrix((np.array(K,np.int64),(I,J)),shape=(nr,nc)).tocsr()
assert mat.nnz==len(K)
print("augmented",mat.shape,mat.nnz,flush=True)
v.check_inverse((mat@mat.T).toarray())

den = 10**14
path = here/"centered.json"
if "--propose" in sys.argv:
    # Floating point is used solely to propose an integer vector.
    A = coo_matrix((T,(I,J)),shape=(nr,nc)).tocsr()
    B = np.linalg.inv((A@A.T).toarray())
    trial = np.array([h/den for _,h in points])
    for _ in range(40):
        trial = np.clip(trial,-.99,.99)
        trial -= A.T @ (B @ (A @ trial))
    trial *= .99/np.max(np.abs(trial))
    with path.open("x",encoding="ascii") as f:
        json.dump(np.rint(den*trial).astype(np.int64).tolist(),f,separators=(",",":"))
with path.open(encoding="ascii") as f:
    H = json.load(f)
assert len(H)==nc and all(type(h)==int and 1000*abs(h)<=991*den for h in H)
h0 = [arb(h)/den for h in H]
res = [sum(h0[j]*x for j,x in row) for row in entries.values()]
res2 = sum(t*t for t in res)
print("residual",res2.sqrt())
assert res2 < arb("9e-24")
# sigma_min(A)>1/100, thus every coordinate of the correction has size <1e-8.
def corrected(pairs):
    val = sum(x*h0[j] for j,x in pairs)
    err = sum(abs(x) for _,x in pairs)/10**8
    return val-err,val+err
lo,hi=corrected(list(enumerate(cost)))
print("numerator",lo,hi)
lo,hi=2*lo/(N*arb("1.32036")),2*hi/(N*arb("1.32003"))
print("movement",lo,hi)
assert arb(".0027995") < lo < hi < arb(".0028003")
ml,mh=corrected(single)
print("q=7279 raw signed change",ml,mh)
assert arb("50.16925")<ml<mh<arb("50.16926")
print("PASS")
