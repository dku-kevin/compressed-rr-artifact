"""Check the scaled 128-table protocol, its excess interval and packed frames."""
import json
from fractions import Fraction
from pathlib import Path
from subprocess import check_output
import sys

here = Path(__file__).resolve().parent
expected = here.parent / 'expected'

def checked(script):
    return check_output([sys.executable, '-IB', str(here/script)], encoding='utf-8')

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    claims=json.loads((expected/'scaled.json').read_bytes())
    upper=checked('verify_scales.py')
    a,b=claims['protocol_fine_microbits']
    assert f'worst-prior excess microbits [ {a} , {b} ]' in upper
    assert 'absolute derivative bound '+claims['derivative_bound_microbits'] in upper
    assert f"verified 128 tables, {claims['pairs']} pairs, {claims['mixed_cells']} mixed cells" in upper
    lo,hi=map(Fraction,claims['protocol_microbits'])
    assert lo<=Fraction(a)<Fraction(b)<=hi
    print(upper,end='',flush=True)
    print(checked('direct_scales.py'),end='',flush=True)
    codec=json.loads(checked('codec.py'))
    assert codec==json.loads((expected/'scaled-codec.json').read_bytes())
    run=codec['runs'][-1]
    assert run['two_way_roundtrips']==8256 and run['setup']=='fresh per input'
    print('Scaled mixture round trips:',run['two_way_roundtrips'],'payload bytes:',run['downstream_bytes'],run['upstream_bytes'])

