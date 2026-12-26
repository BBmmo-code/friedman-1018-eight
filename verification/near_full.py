"""Additional rows covering 1 < e/g <= 3/2, with near_range and central_check."""
from near_range import Path, json, F, norms, terms, verify
from central_check import sign

def run():
    rows=json.loads(Path(__file__).with_name('near_full.json').read_text('utf8'))
    assert len(rows)==6
    box=((F(5,4),F(3,2)),(1,None),(101,None))
    res=[sign(q,'low',box) for q in norms(rows[0])]
    assert res[0]*res[1]<0 and res[2]!=0
    print('a',res,flush=True)
    U=F(49,100)
    a=(2,3,1,2)
    b=(3,1,2,1)
    data=[(a,(2,1,1),(64,38,35),-1),
          (b,(5,U,1),(57,32,20),-1),
          (b,(2,2,1),(40,20,18),1),
          (b,(2,1,10),(36,16,14),-1),
          (b,(2,U,80),(45,22,14),1)]
    for j,(row,(chart,box,caps,s)) in enumerate(zip(rows[1:],data)):
        res=[verify(terms(q,chart),sgn,box,caps)
             for q,sgn in zip(norms(row),(s,-s,-s))]
        assert res[0]*res[1]<0 and res[2]!=0
        print('bcdef'[j],res,flush=True)

if __name__=='__main__':
    if not __debug__:
        raise SystemExit("Run without -O.")
    run()
