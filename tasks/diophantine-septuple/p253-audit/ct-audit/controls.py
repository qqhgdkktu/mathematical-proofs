"""Small negative controls. All edits are to in-memory copies."""
from copy import deepcopy
from pathlib import Path
import sys
import audit

def rejected(location,callback):
    try:
        callback()
    except AssertionError as error:
        tr=error.__traceback__
        while tr.tb_next:
            tr=tr.tb_next
        got=tr.tb_frame.f_code.co_name
        assert got==location,(location,got)
        print('rejected in',location)
        return
    raise AssertionError('missing rejection in '+location)

if __name__=='__main__':
    row,c,b=next(audit.cases(Path(sys.argv[1])))
    F,N,funcs,characters=audit.prep(row,c,b)
    # A true model with the correct determinant but the wrong Selmer class.
    wrong=deepcopy(b)
    a=b['aux_models'][0]
    wrong['epsilon_model']={'coefficients':a['sum_coefficients'],'lambda':a['sum_lambda']}
    rejected('recover',lambda: audit.prep(row,c,wrong))
    # A true norm identity with the wrong torsion label.
    wrong=deepcopy(b)
    wrong['functions'][0]['torsion_index']=1
    rejected('functions',lambda: audit.functions(wrong,F,N,list(map(audit.Q,b['left_class'])),b['support']))
    # E and q share their entire quadratic.
    E=funcs[0,0][0]
    rejected('proper_intersection',lambda: audit.proper_intersection(E,E,F))
    # The prime outside the first descent set is still needed for good reduction.
    wrong,doc=deepcopy(b),deepcopy(c)
    p=next(iter(set(b['support'])-set(c['selmer']['support'])))
    wrong['support'].remove(p)
    doc['pairing']['support'].remove(p)
    rejected('factors',lambda: audit.prep(row,doc,wrong))
    # A false finite contribution should fail at its own place.
    rec=deepcopy(b['local_rows'][0])
    rec['hyperplane_products'][0]['eps_2']*=-1
    rejected('finite',lambda: audit.finite(rec,F,N,funcs,characters))
    # The same Q2 witness with conjugacy coordinates replaced by a rational abscissa.
    if len(sys.argv)>2:
        _,doc,b=next(d for d in audit.extras(Path(sys.argv[1]),Path(sys.argv[2])) if d[0]['id']=='S3389')
        rec=next(t for t in doc['selmer']['local_witnesses'] if t['kind']=='unramified2')
        rec['w']='0,0'
        rejected('verify_basis',lambda: audit.verify_basis(doc,doc['curve']['quintic_roots'],audit.Q(doc['curve']['P0_W'])))
