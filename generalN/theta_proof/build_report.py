"""Combine the appendices offline and verify links and MathML output."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'residual_proof'))
import build

if __name__=='__main__':
    build.here=here
    build.sections=['report','alt','weighted_v','theta','correction','finish']
    build.main()
