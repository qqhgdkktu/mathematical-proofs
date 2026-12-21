"""Count distinct certified triples across the main census and the appendix."""
import csv
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
ROOT = Path(__file__).resolve().parent


def read_rows(path):
    with path.open() as handle:
        return list(csv.DictReader(handle))


def triple(m, n):
    return m*m-n*n, 2*m*n, m*m+n*n


def main():
    rows = read_rows(ROOT / "joint.csv")
    three, four = set(), set()
    for row in rows:
        t = tuple(int(row[x]) for x in ("u", "v", "w"))
        assert t == triple(int(row["m"]), int(row["n"]))
        assert row["zero_plus"] == row["zero_minus"] == "1"
        three.add(t)
        if row["zero_CD"] == "1":
            four.add(t)
    assert len(three) == len(rows) == 75 and len(four) == 34
    line = set()
    for row in read_rows(ROOT / "joint-line.csv"):
        m = 58 + 8400 * int(row["k"])
        t = triple(m, m-3)
        assert t[2] == int(row["w"])
        line.add(t)
    plane = {triple(1166, 621)}
    assert len(line) == 114 and line & three == line & four == {triple(58, 55)}
    assert not plane & (three | line)
    assert len(three | line | plane) == 189 and len(four | line | plane) == 148
    print("Distinct triples with certificates for three ranks:", len(three | line | plane))
    print("Distinct triples with certificates for four ranks:", len(four | line | plane))


    import subprocess
    joint=read_rows(ROOT / "joint-composite.csv")
    new={(int(r['u']),int(r['v']),int(r['w'])) for r in joint}
    assert len(new)==len(joint)==38 and not new & (three|line|plane)
    cmds=['default(nbthreads,1);setrand(538);']
    for u,v,w in sorted(new):
        for a,b in [(u**2,v**2),(u**4,v**4),(2*u*v,w*w),(-2*u*v,w*w)]:
            cmds.append(f'print(ellrank(ellinit([0,{a+b},0,{a*b},0]))[2])')
    p=subprocess.run(['gp','-q','-s','256M'],text=True,input='\n'.join(cmds)+'\n',capture_output=True,check=True)
    assert not p.stderr and p.stdout.split()==['0']*152,p.stderr
    print('Zero upper bounds on original models:',152)
    print('Combined counts:',len(three|line|plane|new),len(four|line|plane|new))
main()
