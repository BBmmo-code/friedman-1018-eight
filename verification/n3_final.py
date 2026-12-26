from n2_csign import pos,change
from n2_sign import small,bend,Q,json,Path
from u2_normfast import expand

rays={'A':('110','211','221'),'B':('322','211','221'),'C':('322','221','111'),'D':('322','212','111'),
 'E':('312','211','100'),'F':('101','312','100'),'G':('211','110','100')}
def chart(f,mode):
    (p,q,r),(s,t,u),(v,w,z)=[tuple(map(int,g))for g in rays[mode[0]]]
    vals=[]
    for (i,j,k),c in f.terms():
        a,b,d=int(i),int(j),int(k)
        vals.append((a*p+b*q+d*r,a*s+b*t+d*u,a*v+b*w+d*z,int(c)))
    m,n,h,_=map(max,zip(*vals))
    out={(m-i,n-j,h-k):c for i,j,k,c in vals}
    assert len(out)==len(vals)
    return out
def vals(shape):
    limits=[tuple(map(Q,s.split('/')))if '/'in s else(Q(s),Q(0)) for s in shape.split(',')]
    return tuple(1/x for x,y in limits),tuple(x/y if y else Q(0) for x,y in limits)
def verify(f,sgn,mode,shape,caps):
    high,low=vals(shape)
    M=small(f,sgn,high,caps)
    if mode=='Es':M=bend(M,Q(5,4)*high[0]*high[1])
    if mode=='Fs':M=change(M,Q(5,4)*high[1])
    return pos(M,low)
boxes = """G1_0 G 50,1,0.5/1.1 -1 28
G2_1 G 10,4,0.5/1.1 1 16
G3_0 G 1/10,20,0.5/1.1 -1 28
E1 Es 1,50,0.45/1 1 16
E2 Es 2,12,0.45/1 1 16
E5_1 Es 4,3,0.45/1 1 16
E6_0 Es 8,1,0.45/1 -1 16
F4_0 Fs 1/2,12,0.45/1 1 16
F5_0 F 2/4,12,0.5/1.11 1 16
F6_0 F 4,12,0.5/0.8 -1 28
F7_0 Fs 4,12,0.7/1 1 28
C4_1 C 3,1,1 -1 46
C5_0 C 1/3,2.75,1 -1 46
D1 D 5,1,1 -1 16
A6_1 A 1,1,6 1 28
A7_0 A 1,6,1.8 -1 16
A8_0 A 1,1/6,3/6 -1 28
A9_0 A 1,1/6,1.8/3 1 46
B2_0 B 5,1,1 -1 16
B9_1 B 3/5,1,1 1 46
B15_1 B 1/3,5,1 -1 28
B16_0 B 1/3,2,2 -1 46
B11_0 B 2/3,1,3 1 28
B23_0 B 1/2,1/2,5 1 46""".splitlines()

if __name__ == "__main__":
    if not __debug__: raise SystemExit("Enable assertions")
    rows=json.loads(Path("n3_final.json").read_text(encoding="utf8"))
    assert list(rows)==[s.split()[0] for s in boxes]
    for line in boxes:
        tag,mode,shape,sign,cap=line.split()
        caps=(46,48,42) if cap=="46" else (int(cap),)*3
        for f in expand(rows[tag]):
            ok,where=verify(chart(f,mode),int(sign),mode,shape,caps)
            assert ok,(tag,where)
        print(line,len(rows[tag]),'PASS',flush=True)
    print(len(rows),'boxes,',4*len(rows),'strict signs verified')
