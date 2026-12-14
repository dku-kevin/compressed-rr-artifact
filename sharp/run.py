"""Run the two finite-bound checks, construction tests and numerical identities."""
from pathlib import Path
from tempfile import TemporaryDirectory
import json, os, subprocess, sys
here=Path(__file__).resolve().parent

def execute(file,wd):
    return subprocess.check_output([sys.executable,"-B",here/file],cwd=wd,
        env={**os.environ,"OPENBLAS_NUM_THREADS":"1"})

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    with TemporaryDirectory() as wd:
        result=json.loads(execute("finite.py",wd))
        for m in (8,16,32,64):
            name=f"weights{m}.csv"
            assert (Path(wd)/name).read_bytes()==(here/name).read_bytes()
        other=json.loads(execute("crosscheck.py",wd))
        assert result==other["floor_in_trillionths"]
        assert json.loads(execute("verify.py",wd))==json.loads((here/"verified.json").read_bytes())
        numerical=json.loads(execute("test_geometry.py",wd))
        assert numerical["projectors"]==516 and numerical["weighted_gram"]==360
        assert numerical["result"]=="PASS" and numerical["max_abs_error"]<1e-8
        print("PASS finite minima and Bernstein checks",other,flush=True)
        print("PASS direct correction, 10302 overlaps and matrix identities",numerical,flush=True)
