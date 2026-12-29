"""Enclose the derivative normalized by its known zero, using prior quadrature data."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"ratio_tide"/"global"))
from check import R,home,trials,enclosure,M,V,RADIUS,need,prod
data=trials(home/"trials.txt")
rows=[row.split() for row in (home/"sums.txt").read_text().splitlines() if len(row.split())==6]
root=R(".66619729175655",R("1e-13"))
tab={int(r[0]):enclosure(r,data[int(r[0])]) for r in rows}
keys=sorted(tab)
nodes=[R(u-V)/RADIUS for u in keys]
weights=[]
for k,u in enumerate(keys):
    lo,hi=tab[u]
    factor=(R(u)/M-root)**2
    y=R((lo+hi)/2,(hi-lo)/2)/factor-R(".36")
    den=prod(nodes[k]-x for i,x in enumerate(nodes) if i!=k)
    weights.append(y/den)

radius=R(80000)/RADIUS
circle=prod(radius**2-t**2 for t in nodes[:8])
def probe(t):
 const=R(3000)/R(".079")**2 * radius/(radius-abs(t))/circle
 def pair(q):
    p,d=R(1),R(0)
    for z in q:p,d=p*z,p+d*z
    return p,d
 dif=[t-v for v in nodes]
 omega,domega=pair(dif)
 e=2*const*abs(omega)+const*abs(t+(R(V)-root*M)/RADIUS)*(abs(domega)+abs(omega)/(radius-abs(t)))
 v=R(".72")
 for i,w in enumerate(weights):
    p,d=pair(dif[:i]+dif[i+1:])
    v+=w*(2*p+(t+(R(V)-root*M)/RADIUS)*d)
 return v,e,(v-e).lower()

need(len(keys)==16 and all(2*V-v in keys for v in keys),"nodes")
def certify():
    pending=[(-1,0),(0,0)]
    accepted=0; floor=R(2)
    while pending:
        j,s=pending.pop()
        t=R(2*j+1,1)/2**(1+s)
        v,e,low=probe(t)
        if low>R(".17"):
            floor=min(floor,low)
            accepted+=1
            continue
        need(s<25,("unresolved",t,low))
        pending.extend([(2*j,s+1),(2*j+1,s+1)])
    print("PASS h'(u)/(u-u*) > .17 on [.626697,.705697]")
    print("intervals",accepted,"lower",floor)
if __name__=="__main__":certify()
