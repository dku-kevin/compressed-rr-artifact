"""Estimate paired gains under the ten-domain prior and retain all replicates."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import os
import numpy as np

HERE=Path(__file__).resolve().parent
PUBLIC=HERE.parent/'data'


def main():
    bank=(PUBLIC/'capped.bin').read_bytes()
    assert sha256(bank).hexdigest()=='2149723463c5b7311b78e2a74f5d760860c27a1769c1582ae9788c433b789691'
    masks=[int.from_bytes(bank[i:i+4],'little') for i in range(0,len(bank),4)]
    counts=json.loads((PUBLIC/'hosts.json').read_text())['strict']['domains']
    hashed=json.loads((PUBLIC/'domain_masks.json').read_text())
    total=sum(r['count'] for r in counts)
    assert total==74850441
    data=[' '.join(map(str,masks)),' '.join(str(r['count']/total) for r in counts)]
    for cohort in range(32):
        for row in counts:
            ends=hashed[row['domain']][cohort]
            assert len(ends) in (1,2) and len(set(ends))==len(ends)
            data.append(f'{ends[0]} {ends[1] if len(ends)==2 else -1}')
    with TemporaryDirectory() as folder:
        exe=Path(folder)/'model'
        # MinGW's default main-thread stack can be too small for the fixed arrays.
        extra = ['-Wl,--stack,67108864'] if os.name == 'nt' else []
        subprocess.run(['g++','-O3','-std=c++20','-fopenmp',*extra,str(HERE/'rank.cc'),'-o',exe],check=True)
        process=subprocess.run([exe],input='\n'.join(data),text=True,capture_output=True,
                           env={**os.environ,'OMP_NUM_THREADS':os.environ.get('OMP_NUM_THREADS','2')},check=True)
    raw = process.stdout
    diag = np.array([list(map(float,s.split())) for s in process.stderr.splitlines()])
    assert diag.shape == (16*6*4,6)
    summary = {}
    n = 16*32*2048
    for m in (1,2,4,8,16,32):
        summary[m] = {}
        for j, name in enumerate(("fresh","transcript","memoized","permanent")):
            rows=diag[(diag[:,1]==m)&(diag[:,2]==j)]
            assert list(rows[:,0]) == list(range(16))
            weight_sum, squares=map(float,rows[:,3:5].sum(axis=0))
            maximum=float(rows[:,5].max())
            assert 0 < maximum <= weight_sum and weight_sum**2 <= n*squares
            summary[m][name] = {"ess":weight_sum**2/squares,"mean_weight":weight_sum/n,
                                "maximum_weight":maximum,"largest_share":maximum/weight_sum}
    folder=Path(os.environ['ARTIFACT_RESULTS'])
    (folder/'weights.json').write_text(json.dumps(
        {"paths":n,"reports":summary},indent=2)+"\n")
    (folder/'replicates.txt').write_text(raw)
    a=np.array([list(map(float,s.split())) for s in raw.splitlines()])
    assert a.shape==(96,6)
    # The two exact one-report references are separate from the Monte Carlo estimates.
    single=json.loads((HERE.parent/'expected/single.json').read_bytes())
    result={'unit':'native_known_one_report is a probability. Report accuracies are percentages and gains are percentage points.',
            'replicates':16,'paths_per_cohort_per_rep':2048,'cohorts':32,
            'prior_sessions':total,'native_known_one_report':float(Fraction(single['exact_native'])),
            'capped_known_one_report_gain_pp':single['banks']['capped']['gain_percentage_points'],
            'interval':'pointwise Student t, aggregate conditional Monte Carlo uncertainty only',
            'reports':{}}
    for m in (1,2,4,8,16,32):
        rows=a[a[:,1]==m]
        assert list(rows[:,0])==list(range(16))
        vals={}
        for j,k in enumerate(('fresh_native','fresh_capped_gain','memo_native','permanent_early_gain')):
            v=rows[:,j+2]*100
            avg=float(np.mean(v))
            err=float(2.131449545559323*v.std(ddof=1)/4)  # t quantile for 15 df, 0.975.
            vals[k]={'estimate':avg,'mc95':[avg-err,avg+err]}
        result['reports'][m]=vals
    (folder/'rank.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':
    main()
