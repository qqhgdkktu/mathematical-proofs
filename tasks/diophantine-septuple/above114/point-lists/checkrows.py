"""Derive coverage from exact published sextuples, identify global signs independently."""
import csv, re, sys, math, hashlib, json, zipfile
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
assert __debug__
def norm(x): return min(tuple(sorted(x)),tuple(sorted(-t for t in x)))
def sq(t):return t>=0 and math.isqrt(t.numerator)**2==t.numerator and math.isqrt(t.denominator)**2==t.denominator
def catalog(fn):
 assert hashlib.sha256(Path(fn).read_bytes()).hexdigest()=='d10995b7a9c7158d4530970ab25bce1da10957dc8c75fff2da132891b2ac6496'
 with open(fn) as f:rows={row['id']:tuple(map(F,row['entries'].split())) for row in csv.DictReader(f)}
 assert list(rows)==['S%04d'%i for i in range(4388)] and len(set(map(norm,rows.values())))==4388
 return rows
# line numbers in the published markdown downloads
papers={15:(2,'1',25,30,6),108:(2,'2',14,15,1),109:(2,'1',23,30,8),110:(1,'1',11,12,1),222:(2,'1.2',45,53,9),224:(2,'1.2',53,72,9),253:(3,'1.2',61,83,23)}
def derived(rows):
 ids={norm(v):k for k,v in rows.items()}; seen=set()
 for p,(v,thm,i,j,cnt) in papers.items():
  md=Path(f'{p}.md').read_text(); text=md.splitlines()[i-1:j]
  if p==110:text=[' '.join(text)]
  kept=[]
  for n,line in enumerate(text,1):
   line=re.sub(r'\\t?frac\{(\d+)\}\{(\d+)\}',r'\1/\2',line)
   sext=tuple(map(F,re.findall(r'-?\d+/\d+',line)))
   assert len(sext)==len(set(sext))==6 and 0 not in sext,(p,n,line)
   assert all(sq(1+a*b) for a,b in combinations(sext,2))
   key=ids.get(norm(sext)); label=re.search('S[0-9]{4}|N[0-9]{1,2}',line)
   if label:assert label[0]==key or (key is None and label[0].startswith('N'))
   if key is None:
    assert p==224 or p==108 and n==2
    continue
   sign='+' if sorted(sext)==sorted(rows[key]) else '-'
   assert key not in seen; seen.add(key);kept.append(key)
   assert not sq(math.prod(sext))
   yield key,p,v,thm,n,sign,'https://rstation.ai/problems/diophantine_septuple/papers/%s/v%s'%(p,v)
  assert len(kept)==cnt
  print(p,v,thm,cnt,' '.join(kept))
 assert len(seen)==57
 fn=Path('293.zip')
 assert hashlib.sha256(fn.read_bytes()).hexdigest()=='3ea47265d66c3b7d22a2236f47036cf8a02465c98dfcbeec46faed4364603dc0'
 with zipfile.ZipFile(fn) as z:entries=json.loads(z.read('rows.json'))['rows']
 assert len(entries)==12
 for n,entry in enumerate(entries,1):
  key=entry['id']
  sext=tuple(map(F,entry['entries']))
  assert sext==rows[key] and key not in seen
  assert not sq(math.prod(sext)) and all(sq(1+a*b) for a,b in combinations(sext,2))
  seen.add(key)
  yield key,'post293',4,'Section 1',n,'+','https://rstation.ai/r/diophantine_septuple/posts/293'
 assert len(seen)==69
 print('post293 revision 4 section 1',len(entries),' '.join(item['id'] for item in entries))
if __name__=='__main__':
 rows=catalog(sys.argv[1])
 with open('complete.csv','w') as f:
  w=csv.writer(f);w.writerow(['id','source','version','theorem_or_section','entry_in_table_or_display','corpus_sign','url'])
  w.writerows(derived(rows))
