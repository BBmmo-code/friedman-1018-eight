"""Check L>x^2 with x>=25 up to v=x, including an extended strip."""
from n2_csign import trans,trial,Q,json,Path
from u2_normfast import expand
tables={
 'C1':('Us',1,0,25,1,Q(1,4),1),
 'C2':('U',1,0,25,4,Q(1,8),1),
 'C3':('U',25,0,25,8,Q(1,16),1),
 'U1':('Us',1,Q(3,2),25,8,0,1),
 'U2':('U',Q(3,2),Q(5,2),25,8,0,-1),
 'U3':('U',Q(5,2),Q(7,2),25,8,0,1),
 'U4':('U',Q(7,2),Q(9,2),25,8,0,-1),
 'U5':('U',4,5,25,8,0,1),
 'T1':('T',1,2,12,8,0,-1),
 'T2':('T',2,3,8,8,0,1),
 'T3':('T',3,5,5,8,0,1),
 'D':('D',1,0,5,8,0,-1),
 'E':('E',1,0,5,8,0,-1)
}
def check():
    rows=json.loads(Path(__file__).with_name('n2_ceff.json').read_text('utf8'))
    assert set(rows)==set(tables)
    for label,(mode,b,c,r,l,lo,sgn) in tables.items():
        row=rows[label]
        caps=(24,16,24) if mode not in ('D','E') else (32,26,32)
        for i,f in enumerate(expand(row)):
            ok,where=trial(trans(f,mode),sgn,mode,b,c,r,l,lo,caps)
            assert ok,(label,i,where)
        print(label,len(row),sgn,caps,'OK',flush=True)
    print('All 13 tables verified.')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Use assertions.')
    check()
