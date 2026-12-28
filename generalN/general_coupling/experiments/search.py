"""Reproduce all finite numerical experiments and exact counterexamples."""
import csv
import json
from pathlib import Path
from fractions import Fraction
from couplings import np, compute, objective, from_local, exact, fmpq, test

HERE = Path(__file__).resolve().parent
SEED = 322324
BOUNDS = (0.1, 0.2, 0.225, 0.2298032773285294, 0.23)
CANDIDATES = []


def families():
    n = 24
    r = range(1, n+1)
    for b in (1, 2, 3, 4):
        yield 'power', str(b), [fmpq(1, j)**b for j in r]
    for m,q in [(1,5),(1,2),(4,5),(9,10)]:
        yield 'geometric', f'{m}/{q}', [fmpq(m,q)**(j-1) for j in r]
    for h in (1,2,3):
        yield 'mixture', str(h), [(fmpq(1,j)**h + fmpq(1,j)**(h+2))/2 for j in r]
    for k in (2,3,5):
        yield 'piecewise', str(k), [fmpq(1,min(j,k))*fmpq(k,max(k,j))**3 for j in r]
    for q in (2,5,10,100):
        yield 'step', str(q), [fmpq(1)]+[fmpq(1,q)]*(n-1)
    for p in (1,2,4,6,8,10):
        yield 'rational', str(p), [fmpq(2,j+1)**p for j in r]
    yield 'positive_limit','1/1000', [(1+999*fmpq(2,j+1)**8)/1000 for j in r]
    yield 'geometric_mix','1/4',[fmpq(1)]+[fmpq(1,4*3**(j-1)) for j in range(2,n+1)]
    for s in (1,2,3,4):
        a = [fmpq(1)]
        for i in range(1,n):
            a.append(a[-1]*fmpq(i,i+1)**(s if i%2 else 0))
        yield 'alternating', str(s), a


def rows_family():
    exact_rows = []
    for family,parameter,f in families():
        # All rational family inputs are checked exactly throughout the scan.
        first = True
        for n in range(2,len(f)+1):
            c = compute([float(v) for v in f[:n]])
            value = exact(f[:n])
            if abs(c - float(value)) > 5e-8 * max(1.,abs(c)):
                raise ArithmeticError((family,parameter,n,c,float(value)))
            sign = int(value>0) - int(value<0)
            if first and sign < 0:
                exact_rows.append((family,parameter,n+1,str(value),float(value)))
                first = False
            yield family,parameter,n+1,c,float(f[n-1])*c/n,sign
    write("first_negative.csv",["family","parameter","N","exact_c_N","decimal_c_N"],exact_rows)


def minimize(start,b):
    """Projected gradient with clipping and backtracking. No global claim."""
    x = start.copy()
    y,g = objective(x)
    first = y
    for it in range(30):
        # Normalize the maximal component of the step to the box size.
        step = b/max(1e-15,np.max(abs(g)))
        for k in range(16):
            trial = np.clip(x-step*g,0.,b)
            if np.array_equal(trial,x):
                return x,y,first,it
            new_val,new_grad = objective(trial)
            if new_val <= y + 1.e-4 * (g @ (trial-x)):
                break
            step *= .5
        else:
            return x,y,first,it
        change = y-new_val
        x,y,g=trial,new_val,new_grad
        if change < 1.e-10:
            break
    return x,y,first,it+1


def rows_bounded():
    rng = np.random.default_rng(SEED)
    for n in (4,8,13,32,64,128,256,512):
        a = np.arange(1,n)
        for b in BOUNDS:
            starts = [
                ("constant",np.zeros(n-1)),
                ("power",np.full(n-1,b)),
                ("alternating",b*(a%2)),
                ("fast_slow",b*(a<=n//2)),
                ("slow_fast",b*(a>n//2)),
                ("mixture",np.log((1.+a**-b)/(1.+(a+1)**-b))/np.log1p(1/a)),
                ("shifted",b*np.log1p(1/(a+1))/np.log1p(1/a)),
                ("uniform",rng.uniform(0.,b,n-1)),
                ("vertices",b*rng.integers(0,2,n-1))
            ]
            count = 32 if n<=128 else 4
            random_trials = []
            for j in range(count):
                x = (rng.uniform(0.,b,n-1) if j%2 else b*rng.integers(0,2,n-1))
                f = from_local(x)
                random_trials.append((f[-1]*compute(f)/n,x))
            starts.append(("best_random",min(random_trials,key=lambda item:item[0])[1]))
            for label,initial in starts:
                x,y,y0,steps=minimize(np.clip(initial,0.,b),b)
                f=from_local(x)
                raw=compute(f)
                if not np.isclose(f[-1]*raw/n,y,rtol=1.e-9,atol=1.e-10):
                    raise ArithmeticError("inconsistent objective")
                if raw<=0:
                    raise ArithmeticError(f"candidate negative under ratio bound: {n} {b} {label} {raw}")
                if n==64 and label in ("alternating","uniform","power","vertices","best_random"):
                    CANDIDATES.append((b,label,initial,"initial"))
                    CANDIDATES.append((b,label,x,"final"))
                yield n+1,b,label,steps,y0,y,raw,int(np.sum(x==0)),int(np.sum(x==b)),float(np.mean(x))


def feasible_rows():
    # Rational, guaranteed feasible neighbors of selected floating-point profiles.
    # For b ≈ beta_* use a slightly smaller exact rational as the bound.
    grid = 10**8
    for b,label,x,stage in CANDIDATES:
        exact_b=Fraction(str(b))
        if exact_b.denominator > 10000:
            exact_b=Fraction(2298,10000)
        p,q=exact_b.numerator,exact_b.denominator
        w = [grid]
        for j,s in enumerate(x,1):
            prev=w[-1]
            target = int(round(prev*(j/(j+1))**min(s,float(exact_b))))
            y=min(prev,max(1,target))
            rhs=j**p*prev**q
            while (j+1)**p*y**q<rhs:
                y+=1
            if not (0<y<=prev) or (j+1)**p*y**q<rhs:
                raise ArithmeticError("infeasible")
            w.append(y)
        val=exact([fmpq(v,grid) for v in w])
        if not val>0:
            raise ArithmeticError("counterexample to ratio hypothesis")
        lower=int(val*10**8)
        if not (lower>0 and fmpq(lower,10**8)<=val<fmpq(lower+1,10**8)):
            raise ArithmeticError("bad bound")
        yield len(w)+1,str(exact_b),label,stage,lower,grid,json.dumps(w,separators=(',',':'))


def write(name,header,rows):
    with (HERE/name).open("w",encoding="utf-8",newline="") as out:
        wr = csv.writer(out,lineterminator="\n")
        wr.writerow(header)
        count=0
        for row in rows:
            wr.writerow(row)
            count+=1
    print(name,count,"rows",flush=True)


if __name__ == "__main__":
    test()
    write("families.csv",["family","parameter","N","float_c_N","normalized","exact_sign"],rows_family())
    write("bounded.csv",["N","b","start","steps","normalized_start","normalized_final","c_N_final",
                         "num_flat","num_saturated","mean_exponent"],rows_bounded())
    write("feasible.csv",["N","b_exact","start","stage","floor_1e8_c_N","scale","integer_profile"],feasible_rows())
    print("PASS")
