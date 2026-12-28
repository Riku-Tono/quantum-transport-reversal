"""Combine the proof files, convert TeX to MathML, and check references."""
from pathlib import Path
from html.parser import HTMLParser
from urllib.parse import unquote
import re
import subprocess

here = Path(__file__).resolve().parent
sections = 'report joint reduction small edge finite_sizes taper symbols limit diagonal Z_bounds README'.split()

class ProofCheck(HTMLParser):
    def __init__(self):
        super().__init__()
        self.ids, self.hrefs, self.issues = set(), set(), []
        self.nmath = self.nblock = self.ignore = 0
    def handle_starttag(self, tag, attrs):
        attr = dict(attrs)
        if 'id' in attr:
            if attr['id'] in self.ids:
                self.issues.append('Duplicate ID ' + attr['id'])
            self.ids.add(attr['id'])
        if tag == 'a':
            self.hrefs.add(unquote(attr['href']))
        if tag in ('math','code','style','script'):
            self.ignore += 1
        if tag == 'math':
            self.nmath += 1
            self.nblock += attr.get('display') == 'block'
    def handle_endtag(self, tag):
        if tag in ('math','code','style','script'):
            self.ignore -= 1
    def handle_data(self, data):
        if not self.ignore and ('$' in data or '\\' in data):
            self.issues.append('Unconverted math ' + str(self.getpos()) + ' ' + data[:100])
    def verify(self):
        for link in self.hrefs:
            if link.startswith('#'):
                if link[1:] not in self.ids:
                    self.issues.append('Missing ID ' + link)
            elif not (here / link).is_file():
                self.issues.append('Missing file ' + link)
        if self.issues:
            raise ValueError('\n'.join(self.issues))
        print(self.nmath,'MathML formulas,', self.nblock, 'displayed,',len(self.hrefs),'link targets')

def main():
    parts = []
    for name in sections:
        item = (here / (name + '.md')).read_text(encoding='utf-8-sig').strip()
        # Switch between the two offline editions at the start of the report.
        if name == 'report':
            item = item.replace('/report.md) · [Project overview]', '/report.html) · [Project overview]', 1)
            item = item.replace(' · [HTML](report.html)', '', 1)
        # Convert GitHub's backtick-delimited inline math to Pandoc math.
        item = re.sub(r'\$`([^`\n]+)`\$', r'$\1$', item)
        item = re.sub(r'\{\\rm ([^\}]+)\}', r'{\\mathrm{\1}}', item)
        item = item.replace(r'{\bf1}', r'\mathbf{1}')
        item = re.sub(r'\\tag\{([^\}]+)\}', r'\\qquad (\\mathrm{\1})', item)
        item = item.replace('](report.html)', '](#sec-report)')
        item = re.sub(r'^(# .+)$', r'\1 {#sec-' + name + '}', item, count=1, flags=re.M)
        for dest in sections:
            item = item.replace('](' + dest + '.md)', '](#sec-' + dest + ')')
        parts.append(item)
    source = '\n\n'.join(parts) + '\n'
    doc = subprocess.run(['pandoc', '-f', 'markdown+tex_math_dollars', '--standalone',
        '--mathml', '--toc', '--toc-depth=1', '--metadata=toc-title:Contents',
        '--include-in-header=../codex_proof/style.html', '--wrap=none'],
        cwd=here, input=source.encode('utf8'), stdout=subprocess.PIPE, check=True,
        creationflags=getattr(subprocess, 'CREATE_NO_WINDOW', 0))
    check = ProofCheck()
    check.feed(doc.stdout.decode('utf8'))
    check.verify()
    if check.nblock != source.count('$$') // 2:
        raise ValueError('Missing display math')
    (here / 'report.html').write_bytes(doc.stdout)

if __name__ == '__main__':
    main()
