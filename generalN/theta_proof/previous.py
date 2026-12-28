"""Recheck earlier numerical certificates in a temporary directory."""
from pathlib import Path
import subprocess, sys, tempfile

here=Path(__file__).resolve().parent
def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    sys.path.insert(0,str(here.parent/'residual_proof'))
    import reproduce
    with tempfile.TemporaryDirectory() as tmp:
        for label, *args in reproduce.steps:
            if label=='checks':
                args[-1]=tmp
            verify('residual_proof',label,args,tmp)
        for name in ('delta','leak','small675','coverage'):
            verify('delta_proof', name, [name+'.py'],tmp)
    print('PASS')

def verify(folder,label,args,tmp):
    base=here.parent/folder
    run=subprocess.run([sys.executable,'-E','-X','utf8','-B',*args],cwd=base,check=True,stdout=subprocess.PIPE,
                       creationflags=subprocess.CREATE_NO_WINDOW if sys.platform == 'win32' else 0)
    name=label+'.txt'
    (Path(tmp)/name).write_bytes(run.stdout)
    if run.stdout.decode('utf8').splitlines() != (base/name).read_text(encoding='utf-8-sig').splitlines():
        raise RuntimeError(f"Output differs for {label}")
    print(folder,label,'matched',flush=True)

if __name__=='__main__':
    main()
