"""Check strict signs on unbounded p,U,V boxes using only integer arithmetic."""
from central_check import norms, Path, json, comb
from collections import defaultdict
from fractions import Fraction as F

def terms(poly,chart):
    a,b,c,d=chart
    q=defaultdict(int)
    for (i,j,k),value in poly.items():
        for h in range(i+1):
            q[3*(i+j)-h+k, a*(i+j)+c*k, b*(i+j)+d*k]+=value*comb(i,h)
    return {m:c for m,c in q.items() if c}

def verify(poly,s,box,caps=(32,9,10)):
    degree=tuple(map(max,zip(*poly)))
    weights=[[v.numerator**j*v.denominator**(m-j) for j in range(m+1)]
             for m,v in zip(degree,box)]
    lower=defaultdict(int)
    for power,c in poly.items():
        c*=s
        index=tuple(m-j for m,j in zip(degree,power))
        cut=tuple(min(i,b) for i,b in zip(index,caps))
        if c<0 or index==cut:
            for seq,k in zip(weights,power):
                c*=seq[k]
            lower[cut]+=c
    for degree in caps:
        shifted=defaultdict(int)
        for (i,j,k),c in lower.items():
            for h in range(degree-i+1):
                shifted[j,k,h]+=c*comb(degree-i,h)
        lower=shifted
    assert lower[0,0,0]>0 and min(lower.values())>=0
    return s*sum(c!=0 for c in lower.values())

def run():
    rows=json.loads(Path(__file__).with_name("near_one.json").read_text("utf8"))
    charts=[(1,2,0,1),(2,3,1,2),(3,1,2,1)]
    boxes=[[(25,1,F(1,2)),(8,1,4),(5,1,10),(4,1,20)],[(5,1,1)],[(15,F(49,100),1)]]
    signs=[(1,-1,-1),(1,-1,1),(-1,1,1)]
    assert len(rows)==3
    for i,(row,chart) in enumerate(zip(rows,charts)):
        data=[terms(f,chart) for f in norms(row)]
        for box in boxes[i]:
            res=[verify(q,s,box) for q,s in zip(data,signs[i])]
            assert res[0]*res[1]<0 and res[2]!=0
            print(i+1,tuple(map(str,box)),res,flush=True)

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    run()
