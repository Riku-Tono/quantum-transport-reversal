"""Run the slow residual certificate again, leaving the saved table intact."""
from pathlib import Path
import tempfile
import os
import subprocess as sp
import sys

HERE = Path(__file__).resolve().parent
FLAGS = sp.CREATE_NO_WINDOW if os.name == 'nt' else 0

def run(args, **kwargs):
    return sp.run(args, check=True, creationflags=FLAGS, **kwargs)

if len(sys.argv) != 2:
    raise SystemExit('usage: python -B replay.py <compiled residual executable>')

with tempfile.TemporaryDirectory() as tmp:
    inputs = Path(tmp)/'inputs.txt'
    pairs = Path(tmp)/'pairs.txt'
    with inputs.open('wb') as out:
        run([sys.executable,'-B',HERE/'meshprep.py','2048'],stdout=out)
    with inputs.open('rb') as src,pairs.open('wb') as out:
        run([Path(sys.argv[1]).resolve(),'8'],stdin=src,stdout=out)
    print('Identical to saved integers:', pairs.read_text().split()==(HERE/'pairs.txt').read_text().split())
    run([sys.executable,'-B',HERE/'balanced.py',pairs])
    run([sys.executable,'-B',HERE/'check.py',pairs])
