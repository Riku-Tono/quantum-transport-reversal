"""Independent window and coverage checks complementing verify.py."""
from fractions import Fraction as Q
import csv
import gzip
from pathlib import Path

from verify import edges, boost, root, SHORT, GAP


def need(test, reason):
    if not test:
        raise ArithmeticError(reason)


def constants():
    b=Q(203,884);s=2*b;a=1-s
    need(Q(".2296348528949908")<b<Q(".23"),"exponent")
    need(0<2*(b-Q(".2296348528949907"))<Q(1,10**5),"conversion")
    need(4*Q(".99")**1000<1 and 5*Q(".99")**4*Q(SHORT,1000)>1,"gap")
    need((Q(".5")**2*Q(".3"))**442*1024**203>Q("1.3")**884,"first cell")
    need(Q(".227")**2*Q(".5")**2*Q(".3")*16**2>Q(".75")**2,"decrease")
    need(Q("1.3")*(2-s)>2 and Q(".65")*(2-s)>1,"moment")
    need(b/(2*(2-b))<Q(27,400) and 2*(1-b)/(2-b)>Q(".86"),"means")
    need(Q(".5")*root(Q(1024),s,10**6)>9*10**6,"suffix start")
    need(Q(".62")*1000*Q(root(Q(65,64),s,10**6)+1,10**6)*
         Q(root(Q(1,16),a,10**6)+1,10**6)/a+1<270,"linear integral")
    need(2*Q("1.3")**2*(1024*1280)**3<2**63 and
         620*(600*10**5)**2<2**63,"sums")
    need(2*600*3400*10**12<2**63 and
         2*600*(3400-600)<1000*3400,"contact")
    print("PASS exponent conversion and short-distance constants")


def verify_windows():
    # Check each range minimum query with scalar arithmetic, including
    # the closed grid-point boundaries on both sides of a cut.
    count=0
    p=list(map(int,boost.kn))
    q=p+[1024]
    need(p[0]==1 and p[-1]==1024 and all(x<y for x,y in zip(p,p[1:])), "p cover")
    for j,index in enumerate(map(int,boost.idx0),1):
        if j==1:
            need(index==0, "zero first interval")
        else:
            need(p[index]<=j-1 and p[index+1]>=j, "left neighbor")
    for i,(a,b) in enumerate(zip(q,q[1:])):
        for j,(x,y) in enumerate(zip(p,p[1:])):
            low=min(4095,max(0,(a-y)*4096//max(1,1024-y)))
            high=min(4095,max(low,(b-x)*4096//(1024-x)))
            sa,la=divmod(int(boost.aidx[i,j]),4096)
            sb,lb=divmod(int(boost.bidx[i,j]),4096)
            need(sa==sb and la==low and la<=lb<=la+2**sa and
                 lb+2**sb-1==high,"range minimum cover")
            need(bool(boost.valid[i,j])==(y<a),"row mask")
            if i<len(p)-1:
                need(int(boost.dx[i,j])==max(b-x,y-a),"diameter")
                need(bool(boost.onleft[i,j])==(y<=a) and
                     bool(boost.onright[i,j])==(x>=b),"derivative side")
            count+=1
    s=Q(203,442)
    need(root(Q(127,128*1024),-s,10**6)>root(Q(1,1024),-s,10**6)+2,
         "lower distance window")
    need(root(Q(65,64*1024),-s,10**6)+2<root(Q(1,1024),-s,10**6),
         "upper distance window")
    need(4*3*4*10**11*1024**2<2**63 and
         2*len(p)*25*25*10**12<2**63 and
         50*300000*10**6*1024<2**63,"weighted products")
    print("PASS slope and row windows",count,"and dyadic sign threshold")


def verify_tree(index, keys, gap):
    # Traverse in depth-first order with a separate stack. No numerical
    # dual data, counters or generators are shared with verify.prove().
    s=Q(203,442)
    floors={j:root(Q(j,1024),s,1000) for j in range(544,1025)}
    ratio={j:1+root(Q(j,544),s,10**6) if j>544 else 10**6 for j in floors}
    pending=[([SHORT if gap else 0,edges[index],0,0], [660 if gap else SHORT,edges[index+1],1000,1000],0)]
    pos=0
    while pending:
        lo,hi,w=pending.pop()
        lo[2]=max(lo[0]+(GAP if gap else 0),lo[2])
        lo[1]=max(lo[2],lo[1])
        if w:
            lo[3]=max(lo[1],lo[3])
            hi[3]=min(hi[3],(hi[1]*ratio[w]+999999)//10**6)
            hi[1]=min(hi[3],hi[1])
        else:
            lo[3],hi[3]=lo[1],hi[1]
        hi[2]=min(hi[2],hi[1])
        hi[0]=min(hi[0],hi[2]-(GAP if gap else 0))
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
            sizes[3]=end-start if k>544 else 0
        scores=[t*n if n>1 else 0 for t,n in zip([32,10,5,5],sizes)]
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


def verify_records(gap):
    directory = Path(__file__).resolve().parent / ("gap" if gap else "parts")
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
                need(v[8]==0 or 544<=v[8]<=1024,"fourth point")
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
        verify_tree(index,keys,gap)
    need(floor>=10000 and boxes>empty,"conditional floor")
    print("PASS parts",len(files),"boxes",boxes,"empty",empty,"four pivots",use4,"floor/1e8",floor)


if __name__=="__main__":
    constants()
    verify_windows()
    verify_records(False)
    verify_records(True)
