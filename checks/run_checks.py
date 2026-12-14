"""Standard-library numerical checks. Run from any folder with Python 3.11+."""
from pathlib import Path
from subprocess import run
from sys import executable
from tempfile import TemporaryDirectory

here=Path(__file__).resolve().parent
checks=('coefficients','verify_core','verify_cost','verify_frontier',
        'verify_halves','verify_shift','verify_ratio','verify_amplitude')
tables=('fixed_k.csv','ratios.csv','walsh.csv')

def main():
    if not __debug__:
        raise SystemExit("Run without -O or -OO")
    log=[]
    with TemporaryDirectory() as tmp:
        for name in checks:
            p=run([executable,'-IB',str(here/(name+'.py'))],cwd=tmp,
                  capture_output=True,text=True,encoding='utf8')
            if p.returncode:
                raise RuntimeError(name+'\n'+p.stdout+'\n'+p.stderr)
            log.extend(['--- '+name+'.py ---',p.stdout.strip(),''])
        for filename in tables:
            fresh=(Path(tmp)/filename).read_text(encoding='utf8')
            assert fresh==(here/filename).read_text(encoding='utf8'),filename
    log.append('PASS: eight scripts and three tables. Finite checks do not prove asymptotic statements.')
    result='\n'.join(log)+'\n'
    expected=here/'verification.txt'
    assert expected.read_text(encoding='utf8')==result,'Output differs from archived results.'
    print(result,end='')

if __name__=='__main__':
    main()
