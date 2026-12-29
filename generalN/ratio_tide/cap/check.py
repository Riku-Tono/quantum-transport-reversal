"""Rational checks for the capped extension, size bound and witness files."""
from fractions import Fraction as Q
import csv
import gzip
from pathlib import Path

from verify import CAP, edges, boost, root


def need(test, reason):
    if not test:
        raise ArithmeticError(reason)


def verify_transfer():
    b = Q(229, 1000)
    s, a, r = 2*b, 1-2*b, 1-4*b
    need(CAP == 10000 and 2**(20*s.numerator) < (CAP**2)**s.denominator,
         "first-cell switch")
    need(Q(1,2)*a*a > Q(145,1000), "I / A^2")
    need(4**771 > (1/(Q(26,100)*(1-b)*(2-b)))**1000,
         "last quarter")
    need(2**(a.numerator) > (Q(25,32)/a)**a.denominator, "degree")
    need((Q(1,2)**2*Q(3,10))**500 * 1024**229 > Q(13,10)**1000,
         "short-distance coefficient")
    need((16*b/2)**2*Q(3,10) > Q(3,4)**2, "short-distance monotonicity")
    need(2/(2-s) <= Q(13,10), "short-distance moment")
    need(2*a*a*Q(9,10000) == Q(5287752,10**10), "coefficient")
    mu = a*a*(1-r)/(2*r)
    # On each closed interval take the smallest positive prefactor
    # and the largest tail deficit, without rounding fractional powers.
    marks = (180,192,256,512,1024,2048,3500,7000,9800)
    for lo,hi in zip(marks, marks[1:]):
        rhs = 1-(30000+24*hi)/(mu*lo**2)
        need(rhs>0 and Q(hi,CAP)**84 < rhs**229, ("remainder",lo,hi))
    # For larger tau the leading term is nonnegative and
    # (30000+24*tau) tau^(-542/229) decreases.
    need((10000*(30000+24*9800))**229 < 9800**542, "residual at 9800")
    print("PASS capped extension, H_n > 9/10000 for tau <=", CAP)
    target = CAP**1000
    lo,hi = 1,CAP**5
    while hi-lo>1:
        mid=(lo+hi)//2
        if mid**229<=target:
            lo=mid
        else:
            hi=mid
    need(lo**229 <= target < (lo+1)**229,"size threshold")
    print("PASS n <=",lo,"N <=",lo+1,"first possible exception N >=",lo+2)


def verify_windows():
    # Independently check the covering intervals used by the sparse minima.
    count = 0
    p = list(map(int,boost.p_grid))
    q = list(map(int,boost.q_grid))
    need(p[0]==1 and p[-1]<=1024 and all(x<y for x,y in zip(p,p[1:])), "p cover")
    for j,index in enumerate(map(int,boost.qind),1):
        need(q[index]<=j<q[index+1], "q cover")
    for i,(a,b) in enumerate(zip(q,q[1:])):
        for j,(x,y) in enumerate(zip(p,p[1:])):
            low=max(0,(a-1-y)*4096//(1024-y))
            high=min(4095,max(low,(min(1024,b)-x)*4096//(1024-x)))
            sa,la=divmod(int(boost.aind[i,j]),4096)
            sb,lb=divmod(int(boost.bind[i,j]),4096)
            need(sa==sb and la==low and la<=lb<=la+2**sa and
                 lb+2**sb-1==high,"range minimum cover")
            count+=1
    s=Q(229,500)
    # The last cell strictly below delta is the only possible ambiguity
    # when the code compares rounded powers to detect y>=delta.
    need(root(Q(127,128*1024),-s,10**6)>root(Q(1,1024),-s,10**6)+2,
         "distance window threshold")
    need(400*1000*10**6*2**22<2**63 and 2*600*2000*10**12<2**63,
         "weighted products")
    print("PASS row windows",count,"and dyadic threshold")


def verify_tree(index, keys):
    # Traverse in depth-first order with a separate stack. No numerical
    # dual data, counters or generators are shared with verify.prove().
    s=Q(229,500)
    floors={j:root(Q(j,32),s,1000) for j in range(17,33)}
    ratio={j:1+root(Q(j,17),s,10**6) if j>17 else 10**6 for j in floors}
    pending=[([0,edges[index],0,0], [1000,edges[index+1],1000,1000],0)]
    pos=0
    while pending:
        lo,hi,w=pending.pop()
        lo[2]=max(lo[0],lo[2])
        lo[1]=max(lo[2],lo[1])
        if w:
            lo[3]=max(lo[1],lo[3])
            hi[3]=min(hi[3],(hi[1]*ratio[w]+999999)//10**6)
            hi[1]=min(hi[3],hi[1])
        else:
            lo[3],hi[3]=lo[1],hi[1]
        hi[2]=min(hi[2],hi[1])
        hi[0]=min(hi[0],hi[2])
        if any(l>h for l,h in zip(lo,hi)):
            continue
        if pos<len(keys) and keys[pos]==lo+hi+[w]:
            pos+=1
            continue
        k=w or min(floors,key=lambda j:abs(hi[1]-floors[j]))
        sizes=[h-l for l,h in zip(lo,hi)]
        start=max(lo[1],floors[k])
        end=min(1000,(hi[1]*ratio[k]+999999)//10**6)
        if not w:
            sizes[3]=end-start if k>17 else 0
        scores=[t*n if n>1 else 0 for t,n in zip([22,11,4,4],sizes)]
        need(max(scores)>0,("missing leaf",index,pos))
        axis=scores.index(max(scores))
        if axis==3 and not w:
            w=k
            lo[3],hi[3]=start,end
        mid=(lo[axis]+hi[axis])//2
        if axis==1 and sizes[axis]>=8:
            nearest=5*((mid+2)//5)
            if lo[axis]<nearest<hi[axis]:
                mid=nearest
        right=lo.copy()
        left=hi.copy()
        right[axis]=left[axis]=mid
        pending.extend([(right,hi,w),(lo,left,w)])
    need(pos==len(keys),"extra leaves")


def verify_records():
    directory = Path(__file__).resolve().parent / "weights"
    files = sorted(directory.glob("witness_*.csv.gz"))
    need(len(files)==len(edges)-1==21,"part count")
    boxes=empty=use4=0
    floor=10**9
    for index,path in enumerate(files):
        need(path.name==f"witness_{index:02d}.csv.gz","part order")
        count=0
        keys=[]
        with gzip.open(path,"rt",encoding="ascii",newline="") as fp:
            for row in csv.reader(fp):
                v=list(map(int,row[:9]))
                keys.append(v)
                need(all(0<=v[j]<=v[j+4]<=1000 for j in range(4)),"pivot interval")
                need(v[0]<=v[2]<=v[1]<=v[3] and v[4]<=v[6]<=v[5]<=v[7],"order")
                need(edges[index]<=v[1]<=v[5]<=edges[index+1],"part")
                need(v[8]==0 or 17<=v[8]<=32,"fourth point")
                boxes+=1
                count+=1
                use4+=int(v[8]!=0)
                if row[9]=="empty":
                    need(len(row)==10,"empty")
                    empty+=1
                else:
                    weights=list(map(int,row[10:]))
                    floor=min(floor,int(row[9]))
                    need(len(weights)==73 and min(weights)>=0 and sum(weights)<2000*10**8,"weights")
        need(count>0,"empty file")
        verify_tree(index,keys)
    need(floor>=100000 and boxes>empty,"conditional floor")
    print("PASS parts",len(files),"boxes",boxes,"empty",empty,"four pivots",use4,"floor/1e8",floor)


if __name__=="__main__":
    verify_transfer()
    verify_windows()
    verify_records()
