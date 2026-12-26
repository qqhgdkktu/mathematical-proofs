from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(HERE))
if not __debug__: raise RuntimeError("Run these extra tests without -O")
from verify_pairs import *
from tempfile import TemporaryDirectory
from contextlib import redirect_stdout
from io import StringIO
lines=(HERE/"certificates.jsonl").read_text().splitlines()
with TemporaryDirectory() as tmp:
    path=Path(tmp)/"candidate.jsonl"
    def reject(expected):
        try:
            with redirect_stdout(StringIO()):
                verify(path)
        except ArithmeticError as e:
            if not str(e).startswith(f'uncovered d={expected} '): raise
            print(e,flush=True)
        else:
            raise RuntimeError("false positive")
    for pos,line in enumerate(lines):
        path.write_text("\n".join(lines[:pos]+lines[pos+1:]))
        reject(json.loads(line)['d'])
    zero=json.loads(lines[0])
    zero['rows']=[[0]*len(row) for row in zero['rows']]
    zero['rate']=0
    zero['paths']=[]
    path.write_text(json.dumps(zero))
    reject(7)
    print("All 29 deletions and the all-zero combination rejected.")
