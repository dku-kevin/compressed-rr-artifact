"""Validate public selectors and the finite algebra examples offline."""
from pathlib import Path
from tempfile import TemporaryDirectory
from fractions import Fraction as F
import json,subprocess,sys
here=Path(__file__).resolve().parent
root=here.parent
def load(path):return json.loads(path.read_bytes())
def execute(script,*args):
    return json.loads(subprocess.check_output([sys.executable,'-B',str(here/script),*map(str,args)],cwd=here))
def compare(file,res):
    if load(here/file)!=res:raise RuntimeError(str(file)+' differs')
    print('PASS',file,flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable Python assertions')
    compare('../algebra/result.json',execute('../algebra/check_kernel.py'))
    compare('../algebra/algebra.json',execute('../algebra/algebra.py'))
    assert execute('audit.py')['checked'] == 36
    print('PASS 36 independent single-orbit bounds', flush=True)
    compare('tight.json',execute('tighten.py'))
    compare('verify.json',execute('verify.py','--source',here))
    num=execute('crosscheck.py')
    assert num['checked']==36
    print('PASS 36 independent numeric cross-checks',flush=True)
    wire=execute('wire.py')
    compare('wire.json',wire)
    assert len(wire)==15 and sum(x['verified'] for x in wire.values())==123840
    with TemporaryDirectory() as tmp:
        file=Path(tmp)/'top2.json'
        subprocess.run([sys.executable,'-B',here/'top2.py','--artifact',root,'--layouts',here/'data','--out',file],check=True)
        table=load(file)
        compare('top2.json',table)
    c=load(here/'tight.json')['capped']
    assert F(c['cycle32']['upper'],c['xor32']['lower'])<=1-F(755,10000)
    assert F(c['cycle16']['upper'],c['xor32']['lower'])<=1-F(502,10000)
    a=table['banks']['capped']
    assert F(a['cycle32']['top2'])>F(a['xor32']['top2'])
    subprocess.run([sys.executable,'-B',here/'check_lists.py'],check=True)
    print('PASS exact selector comparisons and 123840 packed frames',flush=True)
