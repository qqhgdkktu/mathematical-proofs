"""Recompute Paper 253 v1 positive cases from rows.json with its own generator."""
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile

def regenerate(sup, root, row, reverse):
    out = root / (row['id'] + '_cert.json')
    cmd = [sys.executable, '-B', '-m', 'ctpairing', 'run', '--json',
           '--sextuple=' + ','.join(row['entries']), '--out', str(out)]
    if reverse:
        cmd.extend(['--all-rows','--real-bits','2048'])
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1',
               PYTHONDONTWRITEBYTECODE='1', PYTHONHASHSEED='0')
    env.pop('PYTHONPATH',None)
    r = subprocess.run(cmd, env=env, cwd=sup/'ctpairing', capture_output=True, text=True)
    if r.returncode != 0:
        print(row['id'], 'failed', r.stdout[-240:],r.stderr[-160:], flush=True)
        return False
    info = json.loads(r.stdout)
    print(row['id'], info['status'], info['dim_selmer'],info['ct_rank'],
          info['rank_lower'],info['rank_upper'],len(info['support']),
          info['min_stability_bits'],info['seconds'],flush=True)
    return True


def compare(sup, root, rows, reverse):
    with tarfile.open(sup/'evidence/certificates.tar.xz','r:xz') as t:
        ref={name: t.extractfile(name).read() for name in sorted(t.getnames()) if name.endswith('.json')}
    matched = same_math = 0
    for row in rows:
        id = row['id']
        name=id+'_cert.json'
        if not (root/name).exists():
            print(id,'missing')
            continue
        a,b = json.loads(ref[name]), json.loads((root/name).read_bytes())
        c=id+'_cert_data.json'
        raw = (root/c).read_bytes()
        if sha256(raw).hexdigest() != b['certificate']['companion_sha256']:
            raise ValueError('Companion checksum mismatch')
        diff = [k for k in sorted(a.keys() | b.keys()) if a.get(k) != b.get(k)]
        ac,bc = [json.loads(data)['left_blocks'] for data in (ref[c],raw)]
        leftdiff=[k for k in ac[0] if ac[0][k] != bc[0][k]]
        if ref[c] == raw and not (set(diff)-{'environment'}):
            matched += 1
        else:
            print(id,'different',diff,'first_block',leftdiff)
        ag=a['pairing']
        bg=b['pairing']
        same = (a['conclusion']==b['conclusion'] and a['curve']==b['curve'] and
                a['torsion']==b['torsion'] and a['selmer']['basis']==b['selmer']['basis'] and
                ag['full_matrix']==bg['full_matrix'] and ag['matrix']==bg['matrix'] and
                ac[0]['global_products']==bc[0]['global_products'])
        if reverse:
            same = same and len(bc)==2 and all(
                block['global_products']==[dict(zip(bg['full_basis'],bg['full_matrix'][bg['full_basis'].index(block['left_label'])]))]*4
                for block in bc)
        same_math += bool(same)
    print('rows',len(rows),'identical_except_environment', matched,
          'same_curve_torsion_basis_pairing_and_conclusion',same_math)
    return same_math == len(rows)

if __name__ == '__main__':
    sup = Path(sys.argv[1]).resolve()
    reverse = '--reverse' in sys.argv
    rows=json.loads((sup/'rows.json').read_text())['rows']
    assert len(rows)==len(set(row['id'] for row in rows))==23
    print('python',sys.version.split()[0], 'all_rows',reverse)
    print('id status dim_sel2 ct_rank lower upper support min_margin seconds')
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as d:
        root=Path(d).resolve()
        with ThreadPoolExecutor(max_workers=2) as pool:
            jobs=[pool.submit(regenerate,sup,root,row,reverse) for row in rows]
            ok=[job.result() for job in as_completed(jobs)]
        if not compare(sup,root,rows,reverse) or not all(ok):
            sys.exit(1)
