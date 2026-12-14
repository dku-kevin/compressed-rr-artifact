"""Check the four Lean sources and their printed axiom reports."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import argparse, subprocess, re
root=Path(__file__).resolve().parent
parser=argparse.ArgumentParser()
parser.add_argument('--lean',default='lean')
parser.add_argument('--jobs',type=int,default=2)
parser.add_argument('--logs',help='optional directory for stdout')
args=parser.parse_args()
def check(f):
    src=f.read_text(encoding='utf-8-sig')
    if re.search(r'\b(sorry|admit|native_decide|axiom|unsafe|implemented_by|extern)\b',src):
        raise SystemExit('Unexpected token: '+f.name)
    assert re.findall('^import (.*)',src,re.M)==['Std']
    run=subprocess.run([args.lean,'-s','65536','-t0',str(f.relative_to(root))],cwd=root,capture_output=True)
    s=(run.stdout+run.stderr).decode('utf8',errors='replace').replace('\r\n','\n')
    if args.logs:
        dest=Path(args.logs);dest.mkdir(exist_ok=True)
        (dest/(f.stem+'.txt')).write_text(s,encoding='utf8',newline='\n')
    if run.returncode or re.search(r'sorryAx|error:|warning:|Lean\.ofReduceBool|Lean\.trustCompiler',s):
        print(f.name,run.returncode,s[:1100],flush=True)
        raise ValueError(f.name)
    n=s.count('does not depend on any axioms')
    a=s.count('depends on axioms:')
    assert n+a==src.count('#print axioms')>0
    for group in re.findall(r'depends on axioms: \[(.*?)\]',s):
        assert set(group.split(', '))<={'propext','Classical.choice','Quot.sound'}
    print(f.name,'PASS',n,'axiom-free and',a,'using standard Lean axioms',flush=True)
    return n,a
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run with assertions enabled.')
    print(subprocess.check_output([args.lean,'--version'],text=True).strip(),flush=True)
    files=sorted(root.glob('*.lean'))
    assert len(files)==4
    with ThreadPoolExecutor(args.jobs) as pool:
        values=list(pool.map(check,files))
    n,a=map(sum,zip(*values))
    print('PASS.',len(files),'Lean files.',n+a,'axiom reports:',n,'empty,',a,'standard axioms only.')
