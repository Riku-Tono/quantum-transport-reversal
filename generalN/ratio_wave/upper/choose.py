"""Choose a single trial vector numerically. The proof only uses trial.json."""
from pathlib import Path
import sys
import json
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"ratio_break"/"upper"))
from choose import Clip,np

def proposal():
    clip=Clip(.229634852894991,.6661973,14,4,7)
    X,rhs,w=clip.matrix(100,.22,420,.19)
    W=w**.25
    z=np.linalg.lstsq(W[:,None]*X,W*rhs,rcond=3e-15)[0]
    return np.rint(z.reshape(3,-1)*10**18).astype('int64').tolist()

if __name__=="__main__":
    print(json.dumps(proposal()))
