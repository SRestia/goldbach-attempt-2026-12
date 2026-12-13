"""Run from BFI1P with D:/anaconda/python.exe -B audit.py. Read LP1P only."""
import os
import sys
import hashlib
from pathlib import Path
from collections import defaultdict
from fractions import Fraction

for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[var] = "1"
sys.dont_write_bytecode = True
root = Path(__file__).resolve().parent.parent / "LP1P"
sys.path.insert(0, str(root))
import controls
import verify
from verify import arb, N, log, psi


def readonly(name, *args, **kw):
    assert name in ("certificate.json", "dual.json")
    assert (not args or args[0] == "r") and kw.get("mode", "r") == "r"
    return open(root / name, *args, **kw)


def run():
    assert __debug__ and "--emit-dual" not in sys.argv
    assert hashlib.sha256((root / "certificate.json").read_bytes()).hexdigest() == (
        "018ea5bab4490d24b381b56ef92b61b335d55cf84ac76278c6e750a34ebbd634")
    verify.open = controls.open = readonly
    verify.run()
    controls.run()
    joint = defaultdict(arb)
    for m, left, right in controls.data():
        for p in left:
            if p > 75:
                break
            for b in left:
                if 243 <= b <= 1278:
                    joint[p*b] += abs(controls.D(right))*log(b)*psi(p)
    assert (len(joint), min(joint), max(joint)) == (1823, 7279, 93221)
    for q in (7279, 45251, 93221):
        print("exponent", q, log(q)/log(N))
    limit = (1 - Fraction(15,100) - Fraction(7,10)*Fraction(49,100))/Fraction(95,100)
    assert limit == Fraction(507,950)
    for x,y in [(1,2),(101,200),(13,25),(507,950),(4,7),(153,256),(3,5),(66,107),(5,8),(69,100)]:
        k = int(N**(x/y)+1.e-6)
        assert k**y <= N**x < (k+1)**y
        tail = sum((v for q,v in joint.items() if q>k),arb(0))
        print(x,y,k,sum(q<=k for q in joint),2*tail/(N*arb("1.32003")))


if __name__ == "__main__":
    run()
