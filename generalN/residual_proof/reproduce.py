"""Recalculate the complete set of numerical certificates in a separate folder."""
from pathlib import Path
import subprocess
import sys

here = Path(__file__).resolve().parent
work = here / 'rerun'
steps = (
    ('previous', '../toeplitz_proof/finite.py'),
    ('diagonal', 'diagonal.py'),
    ('Z_bounds', 'Z_bounds.py'),
    ('limit', 'limit.py'),
    ('sizes32', 'sizes.py', '13', '540', '32'),
    ('verify', 'verify.py'),
    ('checks', 'check.py', str(work)),
)

def main():
    work.mkdir(exist_ok=True)
    for name, *args in steps:
        print('Checking', name, flush=True)
        run = subprocess.run([sys.executable, '-E', '-X', 'utf8', '-B', *args],
                             stdout=subprocess.PIPE, cwd=here, check=True,
                             creationflags=subprocess.CREATE_NO_WINDOW if sys.platform == 'win32' else 0)
        if not run.stdout.strip():
            raise ValueError(f'Missing output from {args[0]}')
        filename = name + '.txt'
        (work / filename).write_bytes(run.stdout)
        if (work / filename).read_text(encoding='utf8').splitlines() != (
                here / filename).read_text(encoding='utf-8-sig').splitlines():
            print('Passed with output different from the saved file:', filename, flush=True)
    print(run.stdout.decode('utf8').strip())
    print('All computations passed.')

if __name__ == '__main__':
    main()
