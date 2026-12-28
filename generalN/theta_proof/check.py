"""Rerun each new certificate, verifying that the accompanying record matches."""
import subprocess
import sys
from pathlib import Path

def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    base=Path(__file__).resolve().parent
    for item in ('alt','weighted_v','correction','theta','finish','sanity'):
        run=subprocess.run([sys.executable,'-E','-X','utf8','-B',item+'.py'],
                           cwd=base,check=True,stdout=subprocess.PIPE,
                           creationflags=subprocess.CREATE_NO_WINDOW if sys.platform == 'win32' else 0)
        lines=run.stdout.decode('utf-8').splitlines()
        if not lines[-1].startswith('PASS'):
            raise RuntimeError(item)
        if lines!=(base/(item+'.txt')).read_text(encoding='utf-8-sig').splitlines():
            raise RuntimeError('Output differs: '+item)
        print(item,'matched',lines[-1],flush=True)

if __name__=='__main__':
    main()
