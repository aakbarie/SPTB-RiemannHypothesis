"""Check declarations against the compiler transcript from check.sh."""
from pathlib import Path
import re
import sys
log = Path(sys.argv[1] if len(sys.argv)>1 else 'build.log').read_text()
units = re.findall(r'^Checking (\w+)$',log,re.M)
sources = list(Path('.').glob('*.lean'))
def require(test, message):
    if not test:
        raise SystemExit(message)
require(sorted(units)==sorted(f.stem for f in sources),'Module list mismatch')
src='\n'.join(f.read_text() for f in sources)
require(not re.search(r'\b(sorry|admit|sorryAx|axiom|unsafe)\b',src),'Source audit failed')
require('error:' not in log and 'warning:' not in log,'Compiler diagnostics found')
expected = re.findall(r'^#print axioms (\S+)',src,re.M)
decls = re.findall(r'^(?:lemma|theorem) (\S+)',src,re.M)
require(sorted(x.split('.')[-1] for x in expected)==sorted(x.split('.')[-1] for x in decls),'Missing print checks')
allowed = {'propext','Classical.choice','Quot.sound'}
seen=[]
for line in log.splitlines():
    if not line.startswith("'"):
        require(line.startswith(('Lean (version ', 'Checking ')) or not line.strip(), 'Unexpected build diagnostic '+line)
        continue
    match=re.fullmatch(r"'([^']+)' (?:does not depend on any axioms|depends on axioms: \[(.*)\])",line)
    require(match,'Unexpected log line '+line)
    seen.append(match[1])
    if match[2]:
        require(set(match[2].split(', '))<=allowed,'Unexpected dependency '+line)
require(sorted(x.split('.')[-1] for x in seen)==sorted(x.split('.')[-1] for x in expected) and len(set(seen))==len(expected),'Transcript mismatch')
print(f'{len(units)} modules. {len(seen)} theorem and lemma checks. Zero placeholders. Axiom audit passed.')
