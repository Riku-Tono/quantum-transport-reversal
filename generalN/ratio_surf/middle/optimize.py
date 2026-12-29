"""Multi-start and constrained searches, numerical only. Needs Python and NumPy."""
from multi import np,Model,U,target,mesh,base,csv
from functools import lru_cache


def solve(evaluate,a,free,maxit=40):
    """Frank-Wolfe with backtracking. Clamped entries may force an extra kink."""
    x = a.copy()
    trace = []
    for it in range(maxit):
        f,g = evaluate(tuple(x))
        trace.append(f)
        delta = ((g<0)-x)*free
        gap = -delta@g
        if gap < 2e-13:
            return x,f,gap,trace
        for j in range(30):
            h = 2.**(-j)
            xn = x+h*delta
            fn,_ = evaluate(tuple(xn))
            if fn <= f-.005*h*gap:
                x = xn
                break
        else:
            raise ArithmeticError("no decrease")
    raise ArithmeticError("iteration cap")


def pattern(x):
    return "".join("0" if a==0 else "1" if a==1 else "*" for a in x)


def starts(r,random_count,seed):
    n = len(r)-1
    rng = np.random.default_rng(seed)
    for i in range(n+1):
        yield "prefix",(np.arange(n)<i).astype(float)
    for i in range(1,n):
        yield "suffix",(np.arange(n)>=i).astype(float)
    for i in range(2):
        yield "alternating",((np.arange(n)+i)%2).astype(float)
    for i in range(random_count):
        yield "continuous",rng.random(n)
        yield "vertices",rng.integers(0,2,n).astype(float)


def run(r,power,nrand,seed,writer,n=2,ng=2,force=False):
    model = Model(r,n=n,ng=ng)
    evaluate = lru_cache(None)(lambda v:model.evaluate(np.array(v),power))
    t = target(r)
    ref,g = evaluate(tuple(t))
    signed = g*(1-2*t)
    rng = np.random.default_rng(seed+1)
    a = rng.random(len(t))
    step = 2e-5
    fd = []
    for k in range(4):
        v = np.sign(rng.uniform(-1,1,len(a)))
        dy = evaluate(tuple(a+step*v))[0] - evaluate(tuple(a-step*v))[0]
        fd.append(abs(evaluate(tuple(a))[1]@v-dy/(2*step)))
    solutions = set()
    free = np.ones_like(t)
    iterations = 0
    for j,(kind,a) in enumerate(starts(r,nrand,seed)):
        x,h,gap,trace = solve(evaluate,a,free)
        iterations = max(iterations,len(trace)-1)
        solutions.add(pattern(x))
        writer.writerow([len(t),power,j,kind,-1,trace[0],len(trace)-1,h-ref,gap,pattern(x)])
    print("cells",len(t),"power",power,"starts",j+1,"longest",iterations,
          "final",sorted(solutions),"ref",ref,"signed min",min(signed),"FD",max(fd),flush=True)
    if not force:
        return
    best = None
    for i in range(len(t)-1):
        free = np.ones_like(t)
        free[i:i+2] = 0
        for k,a in enumerate((t.copy(),rng.random(len(t)))):
            a[i:i+2] = [0,1]
            x,h,gap,trace = solve(evaluate,a,free)
            writer.writerow([len(t),power,k,"forced",i,trace[0],len(trace)-1,h-ref,gap,pattern(x)])
            if best is None or float(h)<best[0]:
                best = float(h),i,x
    print("forced",2*(len(t)-1),"gap",best[0]-ref,"i",best[1],pattern(best[2]),flush=True)


def exhaustive(r,writer):
    m = Model(r,n=2,ng=2)
    n = len(r)-1
    ref = m.evaluate(target(r))[0]
    best = {}
    for mask in range(2**n):
        a = np.array([(mask>>j)&1 for j in range(n)],dtype=float)
        y,g = m.evaluate(a)
        switches = int(np.count_nonzero(np.diff(np.r_[1,a])))
        gap = float(y-ref)
        row = (gap,pattern(a),min(g*(1-2*a)))
        if switches not in best or gap<best[switches][0]:
            best[switches]=row
        writer.writerow([pattern(a),switches,*row[::2]])
    print("vertices",2**n)
    for k,v in sorted(best.items()):
        print("switches",k,v[1],"gap",v[0])


if __name__=="__main__":
    with (base/"corners.csv").open("w",newline="",encoding="ascii") as f:
        out=csv.writer(f,lineterminator="\n")
        out.writerow(["pattern","switches","H_minus_ref","min_signed_gradient"])
        exhaustive(mesh(8),out)
    with (base/"search.csv").open("w",newline="",encoding="ascii") as f:
        out=csv.writer(f,lineterminator="\n")
        out.writerow(["cells","power","start","kind","forced_i","initial","steps","loss_minus_ref","FW_gap","final"])
        for q in [0,2]:
            run(mesh(8),q,128,375,out,force=True)
            run(mesh(16),q,70,511,out,force=True)
            run(mesh(24),q,12,635,out,force=True)
