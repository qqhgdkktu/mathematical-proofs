"""Compare Paper 253 v1 Table 2 and its own checker. Requires the trusted verifier."""
from pathlib import Path
import json
import re
import sys
import tarfile
import tempfile
import importlib.util
from hashlib import sha256

def load_checker(path):
    spec=importlib.util.spec_from_file_location('upstream_verifier',path)
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod.verify_certificate

def main():
    sup=Path(sys.argv[1])
    paper=Path(sys.argv[2]).read_text()
    table=re.findall(r'^\| `(S\d+)` \|[^\n]*?\| (\d+) \| (\d+) / (\d+) \|\s*$',paper,re.M)
    assert len(table)==23
    verify=load_checker(sup/'ctpairing/verify.py')
    with tarfile.open(sup/'evidence/certificates.tar.xz','r:xz') as t:
        saved={name:t.extractfile(name).read() for name in t.getnames()}
    total_sel=total_ct=diff_support=diff_checks=diff_margin=diff_sel=0
    print('id table_sup selmer_sup ct_sup extra_primes extra_product margin_paper margin_replay checks_paper checks_replay')
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as temp:
        for sid,sp,mp,cp in table:
            cert=Path(temp)/(sid+'_cert.json')
            comp=Path(temp)/(sid+'_cert_data.json')
            cert.write_bytes(saved[cert.name])
            comp.write_bytes(saved[comp.name])
            code,report=verify(cert,verbose=False)
            assert code==0 and report['ok']
            doc=json.loads(saved[cert.name])
            block=json.loads(saved[comp.name])['left_blocks'][0]
            S=set(doc['selmer']['support'])
            P=set(doc['pairing']['support'])
            assert P==set(block['support'])==set(row['p'] for row in block['local_rows']) and S<=P
            delta=sorted(P-S)
            assert all(int(doc['curve']['integral_sextic'][-1])%p==0 for p in delta)
            sign=1
            for prime in delta:
                sign*=doc['pairing']['prime_contributions'][str(prime)]
            total_sel+=len(S)
            total_ct+=len(P)
            diff_sel+=int(sp)!=len(S)
            diff_support+=int(sp)!=len(P)
            diff_checks+=int(cp)!=report['checks']
            diff_margin+=int(mp)!=report['min_stability_bits']
            print(sid,sp,len(S),len(P),','.join(map(str,delta)) or '-',sign,
                  mp,report['min_stability_bits'],cp,report['checks'],flush=True)
        print('paper253 totals',total_sel,total_ct,'mismatches vs Selmer',diff_sel,
              'vs CT',diff_support,'vs checks',diff_checks,'vs margin',diff_margin)
        # Replace the primary model with a genuine model of a different class,
        # recomputing both relevant hashes on a temporary copy.
        import audit
        row=next(row for row in json.loads((sup/'rows.json').read_text())['rows'] if row['id']==sid)
        bad=json.loads(comp.read_bytes())
        aux=bad['left_blocks'][0]['aux_models'][0]
        model={'coefficients':aux['sum_coefficients'],'lambda':aux['sum_lambda']}
        bad['left_blocks'][0]['epsilon_model']=model
        doc['certificate']['model_hashes']['epsilon_model']=sha256(
            (json.dumps(model,sort_keys=True,indent=2)+'\n').encode()).hexdigest()
        raw=json.dumps(bad).encode()
        comp.write_bytes(raw)
        doc['certificate']['companion_sha256']=sha256(raw).hexdigest()
        cert.write_text(json.dumps(doc))
        code,r=verify(cert,verbose=False)
        print('control',sid,'another true covering model, upstream success',code==0 and r['ok'])
        try:
            audit.prep(row,doc,bad['left_blocks'][0])
        except AssertionError as e:
            tr=e.__traceback__
            while tr.tb_next:
                tr=tr.tb_next
            assert tr.tb_frame.f_code.co_name=='recover'
            print('control',sid,'independent recover rejected replacement')
        else:
            raise AssertionError('missing geometric rejection')
        comp.write_bytes(saved[comp.name])
        doc=json.loads(saved[cert.name])
        # Negative control on a copy. Geometric checks should reject the identity
        # matrix as a translation by a nonzero two-torsion point.
        bad=json.loads(comp.read_bytes())
        aux=bad['left_blocks'][0]['aux_models'][0]
        aux['translation_matrix']=[[str(int(i==j)) for j in range(4)] for i in range(4)]
        raw=json.dumps(bad).encode()
        comp.write_bytes(raw)
        doc['certificate']['companion_sha256']=sha256(raw).hexdigest()
        cert.write_text(json.dumps(doc))
        code,r=verify(cert,verbose=False)
        print('control',sid,'identity in place of nontrivial translation, upstream success',code==0 and r['ok'])
        try:
            audit.prep(row,doc,bad['left_blocks'][0])
        except AssertionError as e:
            tr=e.__traceback__
            while tr.tb_next:
                tr=tr.tb_next
            assert tr.tb_frame.f_code.co_name=='check_translation'
            print('control',sid,'independent check_translation rejected replacement')
        else:
            raise AssertionError('missing geometric rejection')
if __name__=='__main__':
    main()
