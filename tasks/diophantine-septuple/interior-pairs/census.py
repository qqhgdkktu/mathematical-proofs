"""Create or verify the derived record of the 4,388 rows and the 14 unions."""

from collections import defaultdict
import csv
from hashlib import sha256
from io import StringIO
from itertools import combinations
from pathlib import Path
import sys

from six_pairs import Q, square, test, triple

DIGEST = 'd10995b7a9c7158d4530970ab25bce1da10957dc8c75fff2da132891b2ac6496'


def rows(path):
    assert sha256(path.read_bytes()).hexdigest() == DIGEST
    seen = set()
    with path.open(newline='') as fp:
        for raw in csv.DictReader(fp):
            label = raw['id']
            row = tuple(sorted(map(Q,raw['entries'].split())))
            assert label not in seen and len(set(row)) == 6 and 0 not in row
            assert all(square(1+x*y) for x,y in combinations(row,2))
            seen.add(label)
            yield label,row
    assert len(seen) == 4388


def code(row, subset):
    return ''.join(str(row.index(z)+1) for z in subset)


def record(name, data, write):
    p = Path(__file__).with_name(name+'.csv')
    buf = StringIO()
    writer = csv.writer(buf, lineterminator='\n')
    writer.writerows(data)
    if write:
        p.write_bytes(buf.getvalue().encode())
    assert p.read_bytes() == buf.getvalue().encode()
    print(name, len(data)-1, sha256(p.read_bytes()).hexdigest())


def check(path, write):
    groups = defaultdict(list)
    result = [('id','triple_abc','selected_xy','pairs','zero_square')]
    for label,row in rows(path):
        best, count = test(row)
        assert count == 3
        t,_ = triple(row)
        result.append((label,code(row,t),code(row,best),count,int(row[0]*row[-1] == -1)))
        for j,z in enumerate(row):
            groups[row[:j]+row[j+1:]].append((label,z))
    assert sum(r[4] for r in result[1:]) == 1
    record('rows', result, write)
    unions = [('first','second','triple_abc','selected_xy','failed','position','one_plus_product')]
    seen = set()
    for key, items in groups.items():
        for (i,u),(j,v) in combinations(items,2):
            if u==v or square(1+u*v):
                continue
            row = tuple(sorted((*key,u,v)))
            t,z = triple(row)
            if u not in z or v not in z:
                continue
            assert row not in seen
            seen.add(row)
            failed = tuple(sorted((u,v)))
            assert [p for p in combinations(row,2) if not square(1+p[0]*p[1])] == [failed]
            best,count = test(row,1)
            assert count == 6
            tag = 'selected' if best==failed else 'adjacent' if abs(z.index(u)-z.index(v))==1 else 'nonadjacent'
            unions.append((i,j,code(row,t),code(row,best),code(row,failed),tag,str(1+u*v)))
    assert len(seen)==14
    assert [sum(r[5]==key for r in unions[1:]) for key in ('selected','adjacent','nonadjacent')]==[3,5,6]
    record('unions',unions,write)


if __name__ == '__main__':
    assert len(sys.argv) in (2,3) and sys.argv[2:] in ([],['--write'])
    check(Path(sys.argv[1]), '--write' in sys.argv)
