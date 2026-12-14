"""Rebuild TikZ from 96 replicate rows and exact top-two gains. No rendering library needed."""
import json,statistics as st
from pathlib import Path
from fractions import Fraction as R
from math import factorial
from sys import argv
root=Path(__file__).resolve().parent
def read(f): return json.loads((root/f).read_bytes())

def checked_plot():
    import runpy
    exact=runpy.run_path(str(root/"utility/exact.py"))["gains"]()
    vals=[list(map(float,line.split())) for line in (root/'expected/replicates.txt').read_text().splitlines()]
    times=[1,2,4,8,16,32]
    assert len(vals)==96 and {(r[0],r[1]) for r in vals}=={(i,h) for i in range(16) for h in times}
    tab=read('expected/repeated.json')['reports']
    lines=[r'% Panel (a) uses paired replicates. Panel (b) uses exact integer probability masses.',
        r'\begin{tikzpicture}[x=1cm,y=1cm,font=\footnotesize,outer sep=0pt]',
        r'\definecolor{fresh}{RGB}{0,77,118}\definecolor{early}{RGB}{142,53,26}']
    add=lines.append
    for k,(title,key,col,cap,sty) in enumerate([
        ('(a) Independent reports','fresh_capped_gain','fresh',0.010,'solid'),
        ('(b) Early disclosure (exact)','permanent_early_gain','early',6,'dashed')]):
        dy=3.58 if k==0 else 0
        add(r'\begin{scope}[shift={(0,'+str(dy)+')}]')
        add(r'\node[anchor=west,inner sep=0pt,font=\footnotesize\bfseries] at (0,2.67) {'+title+r'};')
        ticks=5 if k==0 else 3
        for j in range(ticks+1):
            y=j*2.27/ticks
            t=f'{j*cap/ticks:.3f}' if not k else str(int(j*cap/ticks))
            add(fr'\draw[black!23,thin] (0,{y:.5f}) -- (6.0,{y:.5f});')
            add(fr'\node[anchor=east] at (0,{y:.5f}) {{{t}}};')
        add(r'\draw[black!75,thin] (0,2.30) -- (0,0) -- (6,0);')
        def Y(t):return f'{2.27*t/cap:.8f}'
        pts=[]
        for j,h in enumerate(times):
            a=[r[3+k*2]*100 for r in vals if r[1]==h]
            m=st.mean(a)
            e=st.stdev(a)*2.131449545559323/4
            saved=tab[str(h)][key]
            assert max(abs(x-y) for x,y in zip((m,m-e,m+e),(saved['estimate'],*saved['mc95'])))<1e-12
            if k:
                m=float(exact[h])
            pts.append((f'{0.24+1.1*j:.2f}',Y(m),Y(m-e),Y(m+e)))
        add(fr'\draw[{col},{sty},line width=.85pt] '+' -- '.join(f'({x},{y})' for x,y,_,_ in pts)+';')
        for h,(x,y,lo,hi) in zip(times,pts):
            add(fr'\node[below] at ({x},0) {{{h}}};')
            if k:add(fr'\draw[{col},fill=white,line width=.7pt] ({x},{y}) ++(-.054,-.054) rectangle ++(.108,.108);')
            else:add(fr'\draw[{col},fill=white,line width=.7pt] ({x},{y}) circle[radius=1.55pt];')
            if k==0:add(fr'\draw[black,line width=.45pt] ({x},{lo}) -- ({x},{hi}) ({x},{lo}) ++(-.072,0) -- ++(.144,0) ({x},{hi}) ++(-.072,0) -- ++(.144,0);')
        add(r'\end{scope}')
    add(r'\node[rotate=90] at (-1.28,3.0) {Top-two gain (percentage points)};')
    add(r'\node at (3,-.65) {Number of reports};')
    add(r'\end{tikzpicture}')
    return '\n'.join(lines)+'\n'

def check_claims():
    selectors=read('relabel/tight.json')['capped']
    g=read('relabel/top2.json')['banks']['capped']
    assert 10000*selectors['cycle32']['upper'] <= 9245*selectors['xor32']['lower']
    assert 10000*selectors['cycle16']['upper'] <= 9498*selectors['xor32']['lower']
    assert R('0.029445') < (R(g['cycle32']['top2'])-R(g['xor32']['top2']))*10**6 < R('0.029455')
    numeric=read("expected/scaled.json")
    adjusted=tuple(map(R,numeric["protocol_microbits"]))
    assert adjusted==(R("9.969721774"),R("9.969721778"))
    scaled=read("expected/scaled-codec.json")
    assert (factorial(128)-1).bit_length()==717
    assert scaled["bits"]==dict(table=7,permutation=717,down=724,up=5)
    wire=scaled["runs"][-1]
    assert wire["setup"]=="fresh per input" and wire["two_way_roundtrips"]==8256
    assert 8256*724//8==747168==wire["downstream_bytes"] and 8256*5//8==5160==wire["upstream_bytes"]
    low,hi=R("7.99388"),R("9.43075")
    assert hi/low<R("1.18") and R("10.0962")>hi
    assert (136-1).bit_length()==8 and 8+717+5==730
    assert 136*512==68*1024
    plot=(root/'expected/finite.tex').read_text(encoding='ascii')
    for label in ['128 tables (724 bits)','Cyclic, 64 choices (641 bits)','[7.99388,9.43075]',r'\simeq9.96972178','[15.056499,15.066300]']:
        assert label in plot
    for y,l,u,digits in [('2.95',low,hi,(5,5)),('1.95',*adjusted,(9,9)),
                         ('.95',R(selectors['cycle64']['lower'],10**6),R(selectors['cycle64']['upper'],10**6),(6,6))]:
        def fmt(v,n):
            m=v*10**n
            assert m.denominator==1
            return str(int(m)//10**n)+'.'+str(int(m)%10**n).zfill(n)
        assert '('+fmt(l,digits[0])+','+y+')--('+fmt(u,digits[1])+','+y+')' in plot
    print('Five-bit bracket, units, width and payload checks passed.')
if __name__=='__main__':
    check_claims()
    plot=checked_plot()
    if len(argv)==2:
        Path(argv[1]).write_bytes(plot.encode('ascii'))
    else:
        assert plot==(root/'expected/rank.tex').read_text(encoding='ascii')
        print('TikZ reflects six paired estimates and pointwise intervals and six exact early-disclosure gains.')
