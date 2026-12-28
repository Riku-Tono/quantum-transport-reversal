"""Use the project's offline MathML builder with this report and its appendices."""
from pathlib import Path
import sys

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / 'residual_proof'))
import build


if __name__ == '__main__':
    build.here = here
    build.sections = ['report', 'leak', 'small675', 'coverage']
    build.main()
