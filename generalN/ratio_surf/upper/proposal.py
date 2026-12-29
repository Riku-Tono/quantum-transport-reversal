from pathlib import Path
import json
import sys
base = Path(__file__).resolve().parent
sys.path.insert(0,str(base.parents[1]/"ratio_wave"/"variation"))
import switch
from choose import Clip,np
def fit():
    clip=Clip(.22963485289499074,.66619729175,14,4,7)
    X,rhs,w=clip.matrix(100,.22,420,.19)
    W=w**.25
    z=np.linalg.lstsq(W[:,None]*X,W*rhs,rcond=3e-15)[0]
    return np.rint(z.reshape(3,-1)*10**18).astype('int64').tolist()
if __name__=='__main__':
    v=fit()
    lam=switch.fit()
    print(np.abs(lam).sum(axis=1))
    print(np.abs(np.array(v)/1e18).sum(axis=1))
    la=np.rint(lam*1e16).astype('int64').tolist()
    for prefix,data in [('trial',v),('adj',la)]:
        path=base/(prefix+'.json')
        if path.exists():
            if json.loads(path.read_text('ascii'))!=data:raise ValueError(prefix)
        else:path.write_text(json.dumps(data)+'\n',encoding='ascii')
