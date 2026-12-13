"""用有理网格逐组比较 34 的图计数与无序集合分拆，复算 35 的常数。"""
from fractions import Fraction as F
from functools import cache
from itertools import combinations, combinations_with_replacement
from math import factorial


@cache
def partitions(m):
    if m == 0:
        return ((),)
    ans = []
    for parts in partitions(m-1):
        ans.append(parts + ((m-1,),))
        for i, block in enumerate(parts):
            ans.append(parts[:i] + (block + (m-1,),) + parts[i+1:])
    return tuple(ans)


def true_weight(xx, a):
    answer = 0
    for partition in partitions(len(xx)):
        size = len(partition)
        if size <= 2:
            continue
        sizes = sorted(sum(xx[i] for i in block) for block in partition)
        if sum(sizes[:-2]) >= a:
            answer += (-1)**(size-1)*factorial(size-1)
    return answer


def table_weight(gg, jj, a):
    g, l = len(gg), len(jj)
    e = sum(x+y >= a for x, y in combinations(gg, 2))
    b = sum(x+y >= a for x, y, z in combinations(gg, 3))
    w = 0
    if g in (4, 6):
        for pi in partitions(g):
            if all(len(block) == 2 and sum(gg[i] for i in block) >= a
                   for block in pi):
                w += 1
    unit = all(x >= a for x in jj)
    return {(0, 3): 2*unit, (1, 3): -6, (2, 2): e*(-6+2*unit),
            (3, 1): -6*b, (3, 2): 6-12*e, (4, 1): 24-6*(e+b)+2*w*unit,
            (5, 1): 150, (6, 0): 240-18*e-6*b+2*w, (7, 0): 930}.get((g,l),0)


def large_parts(n, lower, total):
    if n == 0:
        if total == 0:
            yield ()
    elif n == 1:
        if total >= lower:
            yield (total,)
    else:
        for x in range(lower, total//n+1):
            for tail in large_parts(n-1, x, total-x):
                yield (x,)+tail


def check_table():
    # N 的对数乘以 200，取 tau=.175, nu=.1, c=.275, a=.325。
    tested = 0
    for g in range(8):
        for l in range(4):
            if g+2*l > 7 or g+l < 3:
                continue
            count, values = 0, set()
            for gg in combinations_with_replacement(range(20,36),g):
                if g >= 2 and gg[0]+gg[1] < 55:
                    continue
                for jj in large_parts(l,55,200-sum(gg)):
                    calc = true_weight(gg+jj,65)
                    via_table = table_weight(gg,jj,65)
                    assert calc == via_table, (gg,jj,calc,via_table)
                    values.add(calc)
                    count += 1
            if count:
                print('g,l',g,l,'samples',count,'coefficients',sorted(values))
                tested += count
    print('total',tested)


def bounds(t):
    nu, c = (1-4*t)/3, (1-t)/3
    a, h = F(1,2)-t, c/2
    d, D = t-h, max(0,3*t-F(1,2))
    m = t-D
    p03 = D**2/(6*a*a*(1-2*a))
    p32 = d**4/(12*h**3*c*c)
    p41 = 2*d**4/(h**4*(1-4*t))
    p51 = d**5/(36*h**5*c)
    p70 = F(930,5040)*F(12,5)*d**6/(720*h**7)
    v60 = (2*D)**5/(720*120*max(h,t-2*D)**6)
    q13 = 4*d**3/(3*nu*c**3)
    q22 = F(3,4)*D**2*(1-a-2*c)/(m**2*c**2)
    q31 = D**3/(4*m**3*(1-3*t))
    q41 = F(9,8)*D**4/(m**4*(1-4*t))
    pos = p03 + p32 + p41 + p51 + p70 + 270*v60
    neg = q13 + (p32 if D else 0) + q22 + q31 + q41 + 150*v60
    return pos,neg


def rounded_upper(r, digits=6):
    scale = 10**digits
    val = -(-r*scale//1)
    return f'{val//scale}.{val%scale:0{digits}d}'


if __name__ == '__main__':
    check_table()
    for value in ['.150','.155','.160','1/6','.168','.170','.172','.175']:
        t = F(value)
        p,q = bounds(t)
        factor = (6*(F('.497')-t)+F('1.65'))/(F('.32')-t)-1
        print(value, *(rounded_upper(x) for x in (p,q,p+factor*q,q+factor*p)))
