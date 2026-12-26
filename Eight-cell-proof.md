# Nonexistence of a labeling of the eight-cell sum-product polyomino

**BBmmo-code (human) and GPT (AI, via OpenAI Codex)**  
Version 1 · 26 December 2026 · [Complete proof package](https://github.com/BBmmo-code/friedman-1018-eight/releases/tag/v1.0.0) · [Contact](https://github.com/BBmmo-code/friedman-1018-eight/issues)

**Abstract.** We prove that the shape \(110/110/101/011\) in Erich Friedman's October 2018 Math Magic problem admits no labeling by distinct positive integers with equal row sums and equal column products. After a symmetry reduction we use two parameterizations by quadratic equations. We construct polynomials taking integer values at the putative rational roots. Exact coefficient tests force these integers strictly between zero and one in absolute value. Other regions are disposed of by divisibility, consecutive-integer bounds and exhaustive checks with proved finite limits. The proof is computer-assisted. Its supplementary files contain the integer coefficients and executable checks.

## Statement and strategy

**Theorem.** There do not exist eight pairwise distinct positive integers \(a,b,c,d,e,f,g,h\) such that
\[
 \begin{array}{ccc}a&b&\cdot\\ c&d&\cdot\\ e&\cdot&f\\ \cdot&g&h\end{array}
 \qquad
 a+b=c+d=e+f=g+h,\qquad ace=bdg=fh .
\]
The dots denote absent cells. The common sum \(S\) and common product \(P\) may differ. The integer 1 is allowed.

The question is the eight-cell diagram in the unknown cases of [Friedman's monthly problem](https://erich-friedman.github.io/mathmagic/1018.html) and in [his list of questions](https://erich-friedman.github.io/mathmagic/unsolved.html). The seven-cell diagram treated in [Saito's proof](https://github.com/retortpasta/mathmagic-1018-7cell-sum-product-polyomino/blob/f1f159be994e8000edfa3a39068d15fee8ab820d/PROOF.md) has a singleton row. Here every row has two entries.

We first rule out \(g=1\) and \(g<a<e\) after normalizing the diagram. In the order \(g<e<a\) we work with a quadratic whose coefficients depend on the bottom two rows. In both orders with \(a<g\), a different quadratic and a collection of integer-valued functions of its root allow uniform estimates on regions extending to infinity. The coefficients in the supplementary files are part of the proof. All the checks use exact arithmetic. Symbols used locally in a subsection are redefined there.

### Common reduction

Swapping the first two rows, and exchanging columns one and two while also exchanging rows three and four, preserve the problem and act transitively on the four upper cells. Thus we may take \(a<b,c,d\). Put
\[
 k=d-a=b-c>0,\quad b=S-a,\quad c=S-d,\quad f=S-e,\quad h=S-g .
\]
Then \(bd-ac=Sk>0\), so \(e/g=bd/(ac)>d/a>1\), and
\[
 k=\frac{(e-g)fh}{Seg},\qquad S>e+g,\qquad N=\frac{eg(e-g)}S\in\mathbb Z_{>0}.
\]
Indeed \(S\le e+g\) would give \(fh\le eg\) and \(k<1\). Reduction modulo \(S\) gives the integrality of \(N\). We also have
\[
 \begin{aligned}
 m&=ae-dg=k\,ae/b>0,\qquad mS=ad(e-g),\\
 x=I&=(e-a)(g-a)/b=dg-S+e+g-a,\\
 Y&=(e-d)(g-d)/c=ae-S+e+g-d,\qquad J=k-m=x-Y .
 \end{aligned}
\]
These identities follow by expanding \(fh\) in terms of \(b\) or \(c\) and using \(ace=bdg\). In particular \(x,Y\) are integers. No common divisor of the labels is canceled.

### The case \(g=1\)

We show that this case forces a repeated entry. All capital letters introduced here are local, except for the common row sum \(S\) and the common product \(P\).

Let \(A=\gcd(S,e)\), and write \(S=AC,\ e=AF\) with \(C>F\ge1\) and \(\gcd(C,F)=1\). The equation \(ace=fh\) gives
\[
 acF=(C-F)(AC-1).
\]
Thus \(F\mid AC-1\). Write \(V=(AC-1)/F\), so \(ac=(C-F)V\). Since \(bd=ace\) and \(bd-ac=Sk\),
\[
 kAC=(C-F)V(AF-1).
\]
Now \(\gcd(V,AC)=1\) and \(\gcd(C,C-F)=1\), hence \(C\mid AF-1\). Put \(W=(AF-1)/C\). Then \(1\le W<A\) since \(e>1\), and \(\gcd(W,A)=1\). The equality \(kA=(C-F)VW\) gives \(A\mid C-F\). Taking \(U=(C-F)/A\), we obtain
\[
 C=F+AU,\qquad FV=AC-1,\qquad CW=AF-1,\qquad
 k=UVW,\qquad ac=AUV.
\]
Define \(M=A^2-WV\). Multiplying by \(F\) gives \(FM=A+W\), so \(M\) is a positive integer. Set \(n=MU\). Since
\[
 F(An+W)=AU(A+W)+FW=A^2U+CW=AC-1,
\]
we have \(V=An+W\) and \(A^2-nAW-W^2=M\), with \(1\le M\le n\). It follows that
\[
 a+c=S-k=AF+n,\qquad ac=AU(An+W),\qquad
 (a-n)(c-n)=A^2U(n-1).
\]
If \(n=1\), then \(a=1\) or \(c=1\), contradicting distinctness since \(g=1\). Hence \(n\ge2\).

**Restricting \(W\).** Set \(X=A-nW\), so \(AX=W^2+M>0\). The monic polynomial
\[
 Q(u)=(u-a)(u-c)
 =u^2-\left(\frac{A(A+W)}M+n\right)u+\frac{An(An+W)}M
\]
cannot take strictly opposite signs at consecutive integers. Let \(D=n^2-n+2\). Expanding
\(MQ(u)=Mu(u-n)+A[(n^2-u)A+(n-u)W]\) gives
\[
\begin{aligned}
 MQ(D-1)&=M(D-1)(n-1)^2+A(n-1)[A-(n-1)W]>0,\\
 MQ(D)&=M[D(D-n)+n-2]-(n+2)W^2-2WX .
\end{aligned}
\]
Here \(D\le n^2\) and \(0<D-n\le n^2-n\), so \(D(D-n)+n-2<n^4\). If \(W\ge n^2\), then \(MQ(D)<n^5-(n+2)n^4<0\), a contradiction. Consequently
\[
 1\le W<n^2,\qquad X=\frac{W^2+M}{A}<\frac Wn+\frac1W<n+1.
\]
In particular \(1\le X\le n\). Substitution of \(A=nW+X\) yields \(W(W-nX)=X^2-M\).

* If \(W>nX\), the left side is at least \(W>nX\ge X^2\), which is impossible.
* If \(W=nX\), coprimality of \(W,X\) gives \(X=1\), so \(M=1,\ W=n\).
* If \(W<nX\), then \(M-X^2=W(nX-W)\ge nX-1\), since \((W-1)(nX-W-1)\ge0\). As \(M\le n\), this forces \(X=1,\ M=n\) and equality in the last inequality. Thus \(W=1\) or \(W=n-1\).

**Eliminating the remaining possibilities.** For \(M=n,\ W=1\), we have \(A=n+1\), and integrality of \(F=(n+2)/n\) forces \(n=2\). Thus \(W=n-1\) as well.

For \(M=n,\ W=n-1\), we have \(A=n^2-n+1\) and
\[
 Q(u)=u^2-n(A+1)u+A(nA+n-1).
\]
The values at \(A+n+1\) and \(A+n+2\) are \(2A+n+1\) and \((4-n)A+2(n+2)\). They have opposite signs for \(n\ge5\) because \(A>2(n+2)\). For \(n=2,3,4\) the discriminants are \(-20,-68,276\), none an integer square.

For \(M=1,\ W=n\), we have \(A=n^2+1\) and
\[
 Q(D)=n^2(n-2)^2-7n+2,\qquad
 Q(D+1)=-5n^3+4n^2-11n+6<0.
\]
For \(n=2,3\) the value \(Q(D)\) is \(-12,-10\), respectively, contradicting \(Q(D-1)>0\). For \(n\ge4\) it is at least \(4n^2-7n+2>0\), contradicting \(Q(D+1)<0\). This completes the exclusion of \(g=1\). The evaluations can also be checked by `verify_identities` in [rows_check.py](verification/rows_check.py), which checks polynomial identities of individual degrees at most eight on grids of nine values in each variable.

### The case \(g<a<e\) with \(g\ge2\)

Since \(f<b\), we have \(d=fh/(bg)<S/2\) and \(c>S/2\). Hence \(ae/b=fh/(bc)<2\), giving
\[
 0<-x=\frac{ae}{b}(1-g/a)(1-a/e)<2.
\]
As \(x\) is an integer, \(x=-1\).

**Reduction to a quadratic.** Use local integers
\[
 p=a-g,\qquad t=e-a+1,\qquad \ell=(g-1)p+1 .
\]
Then \(b=p(t-1)\), \(a=p+g\), \(S=g+pt\), \(f=(p-1)(t-1)\), \(h=pt\), so \(p,t\ge2\). Also
\[
 d=\frac{(p-1)t}{g},\qquad c=\frac{\ell t+g^2}{g}.
\]
The equation \(ace=fh\) gives
\[
 a(t+a-1)(\ell t+g^2)=gp(p-1)t(t-1).
\]
Equivalently,
\[
 Mt^2-Bt-C=0,\quad
 M=p^2-(g^2+1)p-g,\quad B=M+a^2\ell+ag^2,\quad C=g^2a(a-1).
\]
Since \(B=gp(p-1)+a(a-1)\ell+ag^2>0\), the equation gives \(M>0\). Thus \(R=p-g^2-1\ge1\), \(M=pR-g\), and the positive integer \(s=Mt-B=C/t\) satisfies
\[
 s(s+B)=MC.
\]
We exclude all positive integer roots \(t\) of this quadratic, even without the condition \(g\mid(p-1)t\).

**Two certificates for \(g\ge80,\ p\ge g^2+15g\).** The four integer arrays `U1,V1,U2,V2` in [exact_branch.py](verification/exact_branch.py) define two pairs \(U,V\) of polynomials in \(p,g\). Entry \((i,j)\), starting at zero, is the coefficient of \(p^ig^j\). Missing entries are zero. Put \(E=MV^2-BUV-CU^2\). For each pair substitute \(p=w+g^2+15g\), then \(g=z+80\), into \(U,V,MV+E,MV-E\). Expansion by the binomial theorem gives nonnegative coefficients and strictly positive constant terms. The numbers of positive coefficients are as follows.

| Pair | \(U\) | \(V\) | \(MV+E\) | \(MV-E\) |
|---|---:|---:|---:|---:|
| 1 | 76 | 104 | 149 | 149 |
| 2 | 87 | 117 | 163 | 164 |

Thus \(U,V>0\) and \(|E|<MV\). From \(s=Mt-B\) and \(st=C\),
\[
 (V-Ut)(MV+Us)=E.
\]
It follows that \(|V-Ut|<1\), forcing \(V=Ut\) for both pairs. This is impossible modulo 2. In lexicographic order of \((p,g,t)\bmod 2\), the pairs of residues of \(U_i t-V_i\) are
\[
 (0,1),\ (1,1),\ (0,1),\ (1,0),\ (1,1),\ (1,1),\ (0,1),\ (1,0).
\]
None is \((0,0)\).

**Adjacent integers for \(g\ge300,\ 1\le R<15g\).** Put \(s_0=(g+1)R-1>0\). Expansion gives
\[
\begin{aligned}
 D(R)&=MC-s_0(s_0+B)\\
 &=R^4+(2g^2+g)R^3+(g^4+g^3-3g^2-2g-2)R^2\\
 &\quad -(4g^4+2g^3+g^2-3g-2)R-g^6+g^4+3g^3+2g^2-1 .
\end{aligned}
\]
This polynomial is strictly convex for \(R\ge0\). We have \(D(0)<0\) and
\[
 D(g)=-g^5-2g^4+3g^2+2g-1<0,\qquad
 D(g+1)=g^5+3g^4+6g^3+6g^2+4g>0.
\]
Convexity gives \(D<0\) on \([0,g]\) and \(D>0\) on \([g+1,\infty)\). Thus \(D(R)\ne0\) for integral \(R\ge1\). For \(R<15g\), the sum of the terms of degrees two to four is less than
\[
 (15g)^4+(2g^2+g)(15g)^3+(g^4+g^3)(15g)^2
 =g^6(225+6975/g+54000/g^2)<249g^6 .
\]
The absolute values of the linear and constant terms sum to less than
\(g^6+(4g^4+2g^3+g^2)15g<2g^6\).
Since \(B>a^2\ell>(g-1)p^3>299g^6\), we obtain
\[
 0<|s-s_0|=\frac{|D(R)|}{s+s_0+B}<1,
\]
contradicting integrality.

**The finite remainder.** For \(80\le g<300,\ 1\le R<15g\), check whether \(B^2+4MC\) is a square and, if so, whether \(B+\sqrt{B^2+4MC}\) is divisible by \(2M\). Together with the preceding two ranges this covers every \(g\ge80\).

For \(2\le g<80\), define
\[
 H=g^3+g^2-g+1,\qquad K=g^2(g^3+g^2+g+2),\qquad J_0=g^3(g+2),
 \qquad T=t-(g-1)p-H.
\]
Expansion gives \(B=M((g-1)p+H)+Kp+J_0\), so
\[
 MT=Kp+J_0+s>0,\qquad
 R=\frac KT+\frac gp+\frac{J_0}{pT}+\frac{s}{pT}.
\]
Hence \(T\ge1\) and \(RT>K\). Since \(p>R\), we get \(J_0/(pT)<J_0/K\le1/2\), the last inequality following from \((g-2)(g^2+g-1)\ge0\). Also \(p\ge g^2+2>2g\). Using \(t>B/M>a^2\ell/M\), we obtain
\[
 \frac{s}{p}=\frac{g^2a(a-1)}{pt}<\frac{g^2 M}{p\ell}<\frac{g^2}{g-1}\le g+2 .
\]
Therefore \(K/T<R<1+(K+g+2)/T\). Put \(N_0=K+g+2,\ q=\lfloor\sqrt{N_0}\rfloor\). For \(1\le R\le q\) use the discriminant test. Otherwise \((R-1)T<N_0\) implies
\[
 1\le T\le\left\lfloor\frac{N_0-1}q\right\rfloor,\qquad
 \max(q+1,\lfloor K/T\rfloor+1)\le R\le
 \left\lfloor\frac{N_0-1}{T}\right\rfloor+1.
\]
For each such pair recover \(p=g^2+1+R,\ t=(g-1)p+H+T\) and test the quadratic directly.

The program [exact_branch.py](verification/exact_branch.py) verifies the coefficient signs and parity tests above. Its finite part checks \(1\,291\,369\) values of \(R\) and \(1\,324\,746\) pairs \((T,R)\) for \(2\le g<80\), then \(625\,130\) values of \(R\) for \(80\le g<300\). None passes. This excludes \(g<a<e\) with \(g\ge2\). Both `python -B rows_check.py` and `python -B exact_branch.py` use only Python's standard library, with assertions enabled.

### A preliminary bound for \(g<e<a\)

In this order let \(w=N\). Expanding the equation for \(k\) gives
\[
 (e-g)^2-kw=w(e^2-g^2-w)/(eg),
 \qquad e\mid w(g^2+w),\quad g\mid w(e^2-w).
\]
Since \(b>S/2\), \(d<2S/g\). For \(g\ge3\) we get \(S^2>ace>e^2 S(1-2/g)\), whence \(w<g^2/(g-2)\). For \(g=2,e\ge16\), the bound \(S^2>a^2e\) gives \(a<S/4,\ d<2S/3,\ S>e^2/3,\ w<6\). For \(g=2,e<16\) use \(w<2(e-2)\le26\).

The second loop of `GridBound.java` checks every \(2\le g\le10000\) with these bounds. Enumerate \(e=uv>g\) where \(u\mid w,\ v\mid g^2+w,\ \gcd(v,w/u)=1\), taking \(u=\gcd(e,w)\). This covers all divisors in question. Apply the other divisibility test, recover \(S=eg(e-g)/w\) and \(P=fh\), and require \(k\) integral and the roots of \(s^2-(S-k)s+P/e=0\) to be distinct integers. They must be \(a,c\) in increasing order. Check all eight labels. There are 50025024 pairs \((g,w)\) in the implemented bounds, and no solution. The sieve works with \(g^2+w<1.45\cdot10^8\) and \(e\le w(g^2+w)<1.75\cdot10^{12}\), reducing factors before modular multiplication and using arbitrary-precision integers for the reconstruction and discriminants. Thus \(g>10000\) in this order. The program's separate check for \(a<g\) is redundant here.

## Exclusion of \(g<e<a\)

**Proposition.** No normalized solution satisfies \(g<e<a\).

We use the bound \(g>10000\) proved separately. Throughout this section \(k=d-a\), \(N=eg(e-g)/S\), and \(I=(a-e)(a-g)/b\). In particular \(N\) and \(I\) are positive integers. The letters \(K\) and \(J_0\) below are local to this section. In particular, \(J_0\) is distinct in meaning from the common parameter \(J=k-m\).

### Identities and the case \(N=1\)

Put \(t=e-g\). From \(Segk=t(S-e)(S-g)\) we obtain the integers
\[
 K=t^2-Nk=\frac{N(e^2-g^2-N)}{eg},\qquad
 T=Ne-Kg=\frac{N(g^2+N)}e,\qquad
 J_0=N^2g-KT=\frac{T^2-N^3}{g}.
 \tag{L1}
\]
Here \(K,T>0\), since \(S>e+g\) gives \(N<et\). Also
\[
 P(X)=(X-a)(X-c)=X^2-(S-k)X+Sgk/t .
\]

If \(N=1\), then \(e=Kg+T,\ g=KT+J_0,\ eT=g^2+1\). When \(T=1\), we have \(e=g^2+1,\ K=g\). Substitution gives
\[
 P(eg+1)=2g^2-g+2>0,\qquad
 P(eg+2)=-g^4(g-2)-2g^2(g-3)-3(g-2)<0 .
\]
When \(T>1\), we have \(J_0\ge1,\ T^2=gJ_0+1>KT\), so \(T>K,\ g\ge K^2+K+1\). Then \(t=(K-1)g+T\ge4\), since \(K=1,\ T\le3\) would imply \(g^2-Tg-T^2+1=0\). For \(v=(g+1)t+K-2\), reduce using \(t^2=(K-2)gt+Kg^2+1\). This gives
\[
\begin{aligned}
 P(v)&=(g+K-1)t^2+[(K-4)(g+1)+1]t+g+4-2K\\
 &\ge t[g(t-3)-2]+g+4-2K>0,\\
 P(v+1)&=[-g(g-K^2+1)-J_0+K-1]t+g+1-K<0 .
\end{aligned}
\]
Each sign change places a root strictly between consecutive integers. Thus \(N\ge2\).

### Root estimates

Write
\[
 M=f/e^2,\quad H=T/N=g-MN=(g^2+N)/e,\quad
 n=f-gk=M(eg+N),\quad I(X)=(g-1)X+g-n .
\]
We have \(I(a)=I\) and
\[
 gP(X)=(X-e)(X-g)-I(X)(S-X).
\]
For a rational number \(v\), put \(u_v=(eM+v-H)/(g-1)\) and \(x_v=eM+u_v\). Then \(I(x_v)=v\) and
\[
 gP(x_v)=e^2M(M-1-v)+e(M-1)(v-g)
            +u_v[(2M-1)e+u_v+v-g].
 \tag{L2}
\]
Since \(e<a<c\), we have \(P(e)>0\), which gives \(M>1-1/g+H/(eg)\). If \(M\le1\), then \(0<u_1<(e+1)/(g-1)\), so (L2) gives
\[
 gP(x_1)<-15e^2/16+e+4e(e+1)/9<0 .
\]
Indeed \(M(2-M)>15/16\), the middle term is less than \(e\), and \(g\ge4\). This would imply \(I<1\). Thus \(M>1\), and \(g>N\).

Let
\[
 i=I+1,\quad \delta=i-M,\quad X=g+1-M,\quad
 u=a-eM=\frac{eM+i-1-H}{g-1}.
\]
In particular \(u>0\), and \(P(a)=0\) gives
\[
 \delta b=u[(2M-1)e+u-X]-(M-1)eX .
 \tag{L3}
\]
When \(T\ge N\), hence \(H\ge1\), we claim
\[
 -g/e<\delta<2/N,\qquad 0<u<(e+1)/N .
 \tag{L4}
\]
For \(v=M-1+2/N\) we have \(0<u_v<(e+1)/N\) and \(X\ge M+2\). From (L2),
\[
\begin{aligned}
 NgP(x_v)&<-2e^2M+(e+1)[(2M-1)e+(e+3)/2-M-2]\\
 &=-e^2/2+(M-1)e-M-1/2<0
\end{aligned}
\]
because \(e>g>2M\). Thus \(a<x_v\), proving the upper bounds. Now \(b=e^2M-e(M-1)-u>e^2(M-1)\), and the right side of (L3) exceeds \(-(M-1)eg\), giving the lower bound.

### The obstruction to integral \(M\)

Suppose \(M\) is integral. Then \(H\) is a positive integer, so (L4) forces \(\delta=0\). In particular \(u\) is integral. From (L3) we get two positive integers
\[
 j=X-2u=\frac{u(e-u)}{e(M-1)+u},\qquad
 r=u-j(M-1)=\frac{u(u+j)}e .
\]
Consequently
\[
 u=j(M-1)+r,\qquad g=M-1+2u+j,\qquad
 eM=(g+1)u+j-MN .
\]
These identities give
\[
 e(H-2M)=(M+j-2)g+M-j-1+(2M+1)N>0.
\]
Set \(D=M-2r\). Substituting \(e=u(u+j)/r\) yields
\[
 MN=uB+j,\qquad B=2r-j-jMD/r.
\]
We have \(MN<g-2M<2u+j\), so \(B<2\). If \(D<0\), then
\(M(2r-M)-r\ge(M-1)/2>0\), implying \(B>2r\), a contradiction. If \(D=0\), then \(B=M-j<2\). For \(j\ge M\) this gives \(MN=M-(j-M)(u-1)\le M\). For \(j=M-1\) it gives \(MN=M(M-1)+M/2\), which is impossible.

Thus \(D\ge1,\ B<2r-3j\). If \(3j\ge2r\), we get \(MN<j\), hence \(j>2M\) and \(B<-1\), contradicting \(u>j\). Therefore \(j<2r/3<M/3\), and \(B=(MN-j)/u>0\). Since
\[
 MN<g-2M=(2j-1)M+2r-j-1<2jM ,
\]
we have \(N<2j,\ j\ge2\). Then \(B>0\) implies \(2r>2+2M(M-2r)/r\), whence \(r>2M/5\). The relations for \(g,u\) and these bounds force \(M\ge13\) because \(g>10000\).

We now have
\[
 (2r-j-1)(u-1)>M(M+j+1).
 \tag{L5}
\]
Replacing \(r\) by \(2M/5\) in the left side gives a smaller value. Its difference from the right side is the concave quadratic
\[
 G(j)=(4M/5-j-1)[j(M-1)+2M/5-1]-M(M+j+1).
\]
Both \(25G(2)=23(M-13)^2+283(M-13)+17\) and \(225G(M/3)=35M^3-368M^2-345M+225\) are positive for \(M\ge13\). This proves (L5). Using \(eM>g(u-1)\) and \(MN<g\), we get
\[
 H<\frac{Mg+1}{u-1}
  =2M+\frac{M(M+j+1)+1}{u-1}
 \le 2M+2r-j-1.
\]
The last inequality uses integrality in (L5). Hence \(MN=g-H>(2j-1)M\), contradicting the integer bound \(N<2j\). We have proved \(M\notin\mathbb Z\).

### A finite check for \(N\le100\)

First \(J_0\ne0\). Otherwise \(N=s^2,\ T=s^3\) for some integer \(s\ge2\). Put \(B=g/s\). Equation (L1) gives
\[
 e=s(B^2+1),\quad K=s^2B,\quad k=(B^2-B+1)^2-B .
\]
The last equation makes the rational number \(B\) a root of a monic integer polynomial, so \(B\) is integral. Then \(M=(B-1)/s>1\), and (L4) gives \(-1/s<\delta<2/s^2\le1/s\). Since \(s\delta\) is integral we get \(\delta=0\), which was excluded above.

Introduce the integers
\[
 v_0=Na-(g+1)t,\qquad p=K-N^2-Nv_0,\qquad R=NT-pg .
\]
Substitution of \(I=(g-1)a+g-n\) and \(Nn=g^2t-T\) gives
\[
 (g-1)p=NT-K+N^2(2-\delta),\qquad
 R=K-p-2N^2+N^2\delta.
 \tag{L6}
\]
For \(T\ge N\) we cannot have \(p=0\). Indeed, \(K=Nl\) with \(l\) integral, and \(K=NT+N^2(2-\delta)>N^2\). This gives \(e/g>K/N>N\) and \(H=e-lg\in\mathbb Z\). By (L4), \(-1<N\delta=Ni-g+H<2\). Zero would make \(M\) integral. If \(N\delta=1\), then \(\gcd(N,g-H)=1\), while
\[
 N=e^2-leg-g^2,\qquad g-H=(l+1)g-e .
\]
It follows first that \(\gcd(e,g)=1\) and then that \(\gcd(N,eg)=1\). Thus \(N\mid eg(e-g)\) implies \(N\mid e-g\). The displayed equations give \(N\mid l\) and \(N\mid g-H\), a contradiction.

Suppose \(2\le N\le100\). Since \(g>10000\), we have \(g>N^2\). For \(1\le T<N^2+N\), enumerate all divisors \(g>N^2\) of \(|T^2-N^3|\), which is nonzero. In the remaining range \(T\ge N^2+N\), (L6) and (L4) force \(p>0\). Indeed \(p<0\) would give \(K>g,\ Ne/g>K\), hence \(T<N^2(1+N/g^2)<N^2+N\).

Here \(J_0>0\), hence \(KT<N^2g\) and \(K<g\). We also have
\[
 p<\frac{N^2(g+4)}{g-1}\le N^2+5,\qquad
 K\le\max(N^3,4N^2).
\]
For the second bound use \(K<Ne/g\) when \(e/g\le N^2\). Otherwise (L6) gives
\(K<g(N^2g/e-1)+N^3/e+3N^2+1<4N^2+1\).

Putting \(NT=pg+R\) in \(T^2+KgT-N^2g^2=N^3\) gives
\[
 (p^2+NKp-N^4)g^2+(2p+NK)Rg+R^2-N^5=0 .
 \tag{L7}
\]
Let \(P_0\) be the positive zero of \(X^2+NKX-N^4\), and put \(Y_0=NT/g\). Then
\[
 0<Y_0-P_0=\frac{N^5}{g^2(Y_0+P_0+NK)}
 <\frac{N^4}{g^2K}<1 .
\]
Since \(-5g<-4N^2-5<R<K<g\), it suffices to test the positive integers \(p\equiv K\pmod N\) from \(\lfloor P_0\rfloor\) to \(\lfloor P_0\rfloor+6\). If \(K\ge4N^2+5\), then \(R>K-p-3N^2>0\) and \(Y_0-P_0<1/g\), leaving only \(\lfloor P_0\rfloor\). Finally \(N^2g/e<Y_0<p+1\), so (L4) and (L6) imply
\[
 K-2p-2N^2\le R<K-p-2N^2+2N,\qquad \gcd(p,N)\mid R.
\]
For each triple \(K,p,R\), solve (L7) for integral \(g>N^2\), allowing for a vanishing quadratic coefficient. If both variable coefficients vanish, then \(R=0\) and the constant coefficient is nonzero.

The program `rows_nbound.py 100` carries out these tests. It also covers the redundant range \(N<g\le N^2\) by enumerating \(e\mid N(g^2+N)\). In each case recover \(e=N(g^2+N)/T\) when necessary, then \(S=egt/N,\ ac=(S-e)(S-g)/e,\ k=ac\,t/(Sg)\). All must be integral, with \(g\mid N(e^2-N)\) by (L1). The discriminant \((S-k)^2-4ac\) must be a positive square with smaller root \(a>e\). Of the \(68\,029\,866\) instances of (L7), 47 yield an admissible pair of integers \(g,T\) for this reconstruction. No branch of the check yields the required integer roots. Hence
\[
 N\ge101 .
 \tag{L8}
\]

### Excluding \(T<N\) and \(p<0\)

Set
\[
 Z=2N-N^2\delta,\qquad
 \beta=g-Ni=H-N\delta=(T+Z)/N-2 .
\]
These are integers, since \(N^2 M=Ng-T\). From (L1) and (L6),
\[
 Z\equiv -T\equiv gp\equiv\beta p\pmod N .
 \tag{L9}
\]

Suppose first that \(T<N\), so \(0<H<1\) and \(e>g^2\). We still have \(\delta<2/N\). In fact for \(v=M-1+2/N\) we have \(0<u_v<M(e+1)/(g-1)\). By (L2),
\[
 \frac{gP(x_v)}{Me^2}<
 -\frac2N+\frac{1+1/e}{g-1}
 \left(2M-1+\frac{M(1+1/e)}{g-1}\right)<0 .
\]
For the last step use \(M<g/N,\ g>N\ge101\), which give
\[
 \frac{2M-1}{e}+(1+1/e)^2\frac M{g-1}
 <\frac3N<1+\frac{2(H-1)}N .
\]
Also \(eM/g<u<u_v<e\). In (L3), using \(X[u+(M-1)e]<Meg\), we obtain
\[
 \delta b>e^2M\left(\frac{2M-1}{g}-\frac ge\right)>0 .
\]
Since \(b<e^2M\), this implies
\[
 Z>0,\qquad gZ<N^2+2T+N^2g^2/e<N^2+(N+2)T.
 \tag{L10}
\]
Now \(-2<\beta<1\). If \(\beta=0\) then \(N\mid g\), hence \(N\mid T\), which is impossible. Therefore
\[
 g=Ni-1,\quad Z=N-T,\quad z=Z/N=1-H.
\]
From \(N\mid eg(e-g)\) we get \(N\mid e(e+1)\), and (L1) gives \(T\equiv K\equiv(e+1)^2\equiv e+1\pmod N\). Hence \(N\mid Z(Z+1)\) and \(Z\ge10\). The integer \(j=(N^3-T^2)/g\) satisfies \(j\equiv T^2\equiv T\pmod N\), so the following quantity is integral.
\[
 w=N-\frac{i(j-T)}N
   =\frac{iH+H^2-1/i-H/N}{1-1/(Ni)} .
\]

We show \(i-2<w<i-1\). First (L10) gives
\[
 z<\frac{2N+2}{N(i+1)+1}<\frac{2.02}{i+1}.
\]
For a lower bound, combine (L3) with \(u=(eM+i-1-H)/(g-1)\) to obtain an identity valid for arbitrary \(H\).
\[
\begin{aligned}
 z&=\frac{N+2H-2}{g-1}+\frac{N(M-1)X}{eM}-E,\qquad z=Z/N,\\
 E&=\frac{N(2M-1)(i-1-H)}{(g-1)eM}
    +\frac{Nu(u-X)}{e^2M}+\frac{N\delta[e(M-1)+u]}{e^2M}.
\end{aligned}
 \tag{L11}
\]
Here \(M=i-(1+H)/N<i\). Using \(g-1=Ni-2\ge0.99Ni,\ e>g^2,\ g\ge201\) and \(u/e<M(1+1/e)/(g-1)\) gives
\[
 E<\frac{2Ni}{(g-1)e}+
       \frac{Ni(1+1/e)^2}{(g-1)^2}+\frac2e
   <\frac2{Ni}.
\]
Moreover \(NiX/(g^2+N)>1-1/N\), since \(X=Ni-M>(N-1)i\) and \(g^2+N<N^2i^2\). We have
\((1-1/N)(1-1/M)>1-1/i-1/N\), since \(M>i-2/N\ge i(1-1/N)\). Therefore (L11) gives
\[
 iz>1+H(1-1/i)-(3+z)/N.
\]
Put \(G=[w-(i-1)](1-1/(Ni))\). Then
\[
 G=2-(i+2)z+z^2-1/i+(z-1/i)/N .
\]
The upper bound on \(z\), together with \(z^2-z\ge-1/4\), gives
\(G>-0.02-1/4-1/2-1/200>-(1-1/(Ni))\).
The lower bound on \(iz\) gives
\[
 G<-z(H+1/i)+(3+2z-1/i)/N<-z/2+5/N\le0 ,
\]
because \(H+1/i=1-z+1/i>1/2\) and \(Nz\ge10\). This proves the strict bounds on \(w\), contradicting integrality.

We now know \(T\ge N\), so (L4) applies. Suppose \(r=-p\ge1\). Equation (L6) gives
\[
 K=NT+(g-1)r+2N(N-1)+Z,\qquad
 e/g>K/N>T+2N-2 .
\]
Here \(Z>0,\ \beta=H-N\delta>-1\), so \(\beta\ge0\). We have \(eM/g>H\), hence \(u>eM/g\), and
\[
 \frac{2M-1}{g}-\frac ge
 =\frac2N-\frac{2H}{Ng}-\frac1g-\frac ge>0
\]
since \(g/e<1/(3N-2),\ H/g=(g/e)(1+N/g^2)<1/N\). The argument using (L3) thus gives (L10) again.

By (L9), \(Z+\beta r\) is a positive multiple of \(N\). But (L1), (L10) and \(N\beta=T+Z-2N\) give
\[
\begin{aligned}
 gN(N-Z-\beta r)
 &=NT^2+[2N(N-1)+Z-r]T+J_0+2Nrg-(N+r)gZ\\
 &>NT^2+N(N-4)T-N^3+ZT+J_0\\
 &\qquad+r[2Ng-(N+3)T-N^2]>0 .
\end{aligned}
\]
Indeed \(g+N/g=(e/g)T/N\) gives \(g>(3-2/N)T-1\), making the last bracket greater than \((4N-9)N>N^2\), while \(J_0>-N^2,\ T\ge N\). This contradiction proves \(p>0\).

### A finite check for \(\beta\le150\)

We have \(\beta\ge0\). Equality would give \(H=e-iK\in\mathbb Z\) and \(1\le H=N\delta<2\), hence \(H=1\) and \(e=g^2+N\). Then \(N\) divides \(e,g,K\), contradicting \(e-iK=1\). Thus \(\beta\ge1\). From \(p>0,\ 1\le H<\beta+2\) and (L6) we obtain
\[
 K<NT+3N^2<N^2(\beta+5),\qquad
 e/g=K/N+H/g<N(\beta+5)+1 .
\]
Since \(g+N/g=(e/g)H\) and \(g=Ni+\beta\), it follows that \(2\le i\le(\beta+5)(\beta+2)\).

In this paragraph and the subsequent finite check suppose \(1\le\beta\le150\). Define
\[
 D=i^2+i-1,\qquad h_0=(\beta+2)i-1,\qquad c_0=(\beta+3)i-\beta-2,
\]
\[
 Q=DZ-c_0N=iN[iz-1-(1-1/i)H],\qquad z=Z/N .
\]
The integer \(Q\) here is called `K` in `rows_beta.py`. We claim that
\[
 |Q|<B_0=i(3\beta+14)+2\beta^2+15\beta+20.
 \tag{L12}
\]
To see this, split \(iz\) according to (L11). For the first term, \(g-1\ge Ni\) gives
\[
 Ni\left|\frac{i(N+2H-2)}{g-1}-1\right|\le 2i(\beta+1)+\beta.
\]
For the second let \(C_*=NiX/(g^2+N)\). We have
\[
 0<1-C_*\le\frac{\beta+M-1}g+\frac N{g^2},\qquad
 \left|1/M-1/i\right|\le\frac{\beta+2}{NMi}.
\]
Using \(i-2/N<M=i+(\beta-H)/N<i+3/2\), we get
\[
 NiH\left|(1-1/M)C_*-(1-1/i)\right|<H(2\beta+i+3).
\]
Finally \(u/e<2/N,\ X/e<H/g,\ |\delta|<1,\ M>i/2\) imply
\[
 i|E|<\frac{2(i+H)}e+\frac4N\left(2+\frac Hi\right)+\frac{iN}e
       <\frac{10+7H/i}N.
\]
For the last inequality use \(e=(g^2+N)/H,\ g\ge Ni,\ H/i<76<N\). Adding the three estimates and using \(H<\beta+2\) proves (L12).

Now \(DT=ih_0N-Q\). Multiplying \(T^2-N^3\) by \(i^3D^2\) and reducing modulo \(g\) gives
\[
 g\mid i^3(h_0\beta+Q)^2+D^2\beta^3 .
\]
The right side is positive, so
\[
 101\le N\le\left\lfloor
 \frac{i^3(h_0\beta+B_0)^2+D^2\beta^3}{i}\right\rfloor .
 \tag{L13}
\]
Also \(T\equiv-g(e-g)^2\pmod N\) and \(N\mid eg(e-g)\) imply \(N\mid T(T+g^3)\), hence
\[
 N\mid Q(Q-D\beta^3).
 \tag{L14}
\]

For completeness we describe the interval filters used to check this finite range. Put
\[
 s=1/N,\quad G=i+\beta s,\quad H_1=i+(\beta-1)s,\quad R_0=G^2+s,
\]
\[
 M=i+(\beta-H)s,\quad X_0=G+(1-M)s,\quad
 U=\frac{M+(i-1-H)Hs^2/R_0}{H_1}.
\]
These are \(G=g/N,\ H_1=(g-1)/N,\ X_0=X/N,\ U=Nu/e\). Substitution in (L6) and (L11) gives
\[
\begin{aligned}
 E_1&=U(U-X_0H/R_0)+\frac{sH}{R_0}
       \left[\frac{(2M-1)(i-1-H)}{H_1}+(H-\beta)(M-1+sU)\right],\\
 Q&=\frac{i[2i(H-1)-\beta+1]}{H_1}
 +H\left[\frac{\beta-H}M-\frac{i(1-1/M)[\beta G+1+i(M-1)]}{R_0}\right]
 -\frac{i^2E_1}M,\\
 p/N&=\frac{H+2+s(\beta-H)-(R_0-s^2H^2)/(GH)}{H_1}.
\end{aligned}
\]
Two more expressions must be integral,
\[
 V=\beta p/N-z,\qquad
 W=\frac{iH^2+\beta}{G}-i\beta^2 z
   =\frac{i(J_0+\beta^2T)}N+N-i\beta^2(\beta+2).
\]
For \(V\) use (L9). For \(W\) use
\((K-g^2)T\equiv-e(e-2g)g(e-g)^2\equiv0\pmod N\), which gives \(J_0\equiv-\beta^2T\pmod N\).

For each \((\beta,i)\) the program starts with (L13). On a closed interval of \(N\) it first bounds \(H=(ih_0-sQ)/D\) using (L12) and \(1\le H\le\beta+2\). It then recomputes the interval for \(Q\) and intersects the resulting range of \(H\) with its previous range, five times. All endpoints are integer multiples of \(2^{-48}\), with outward rounding by integer arithmetic. An empty interval for \(H\), an upper endpoint for \(p/N\) at most zero, or an interval for \(Q,V\) or \(W\) containing no integer excludes that interval of \(N\). Remaining intervals are subdivided or checked directly. For each possible integer \(Q\), the program solves \(ih_0N\equiv Q\pmod D\) and checks (L14), \(T=(ih_0N-Q)/D\ge N\) and \(Ni+\beta\mid T^2-N^3\). Reconstruction then proceeds as in the check for small \(N\).

The run of `rows_beta.py 150` examines \(1\,494\,730\) intervals and \(15\,044\,206\) pairs \(Q,N\). It passes \(1\,016\) triples to reconstruction and finds no solution. We have now proved
\[
 g>10000,\qquad N\ge101,\qquad T\ge N,\qquad \beta\ge151,
 \qquad -g/e<\delta<2/N.
 \tag{L15}
\]

### The two roots and integer polynomials

We complete the proof with polynomial inequalities. The common integer variables are \(e,g,w=N,k,K,a,I,Y\), where \(Y=(d-e)(d-g)/c\). The identities
\[
 I=dg-S+e+g-a,\qquad Y=ae-S+e+g-d
\]
give integrality directly. A word in the indicated letters denotes a product, the empty word denotes 1, and each coefficient dictionary defines an integer polynomial \(F\).

Take \(W=egw\) and use a prime for multiplication by \(W\). Then
\[
 S'=(eg)^2(e-g),\quad k'=eg(e-g)^2-w(e^2-g^2-w),\quad
 K'=W(e-g)^2-wk',\qquad n'=S'-eW-gk'.
\]
By (L1) and the formula for \(P(X)\), the numbers \(\zeta=Wa,\ \bar\zeta=Wc\) are the two roots of
\[
 \zeta^2-A\zeta+B=0,\qquad A=S'-k',\quad B=e^2g^3k'.
\]
The letters \(a,I,Y\), multiplied by \(W\), have the respective linear forms
\[
 \zeta,\qquad (g-1)\zeta+gW-n',\qquad
 (e-1)\zeta+gW-n'-(g+1)k'.
\]
Let \(m_0\) be the longest word length. Replace each letter by its scaled expression and multiply each term of length \(l\) by \(W^{m_0-l}\). Reduction by the quadratic gives \(W^{m_0}F(a)=P_1\zeta+Q_1\). Evaluating at \(\bar\zeta\) instead gives \(W^{m_0}F(c)\). Both \(F(a)\) and \(F(c)\) are integral, since the unscaled linear forms have integer coefficients as functions of \(a\) or \(c\).

For the ranges \(1<e/g\le3\), set
\[
 Z=Q_1(Q_1+AP_1)+BP_1^2,\qquad
 Z_\pm=Z+W^{2m_0}\pm(2Q_1+AP_1)W^{m_0} .
\]
Then \(Z=W^{2m_0}F(a)F(c)\), and \(Z_\pm=W^{2m_0}(F(a)\pm1)(F(c)\pm1)\). If \(Z\ne0\), integrality gives \(Z_+Z_-\ge0\). Each of the following certificates verifies \(Z\ne0,\ Z_+Z_-<0\).

We specify the sign checks used below. After multiplication by the required sign, a polynomial is tested on a product of positive intervals. Common monomial factors may be removed. For \([l,h]\), substitute \((l+hu)/(1+u)\) with \(u\ge0\) and clear the denominator to the original degree. For \([l,\infty)\), one may substitute \(l+u\). Nonnegative coefficients with positive constant prove strict positivity, and checking the extreme coefficients for each subset of finite upper endpoints includes those endpoints. In the reciprocal version for an unbounded variable, substitute \(l/v,\ 0<v\le1\) and clear powers of \(v\). Terms exceeding a cutoff in any reciprocal coordinate can be bounded from below by dropping positive terms and replacing each exponent in negative terms by the smaller of that exponent and its cutoff. Substitute \(v=1/(1+u)\) and clear denominators. All checks use integer arithmetic.

### Ratios between 1 and \(3/2\)

Suppose \(1<e/g\le3/2\). For this subsection put
\[
 p=\frac g{e-g}\ge2,\qquad A_0=\frac{(e-g)^2}{Ng},\qquad B_0=\frac Np .
\]
Then \(1\le K<N(e-g)(1/g+1/e)<2B_0\). We also claim \(A_0>49/100\). Indeed put \(z=dg/c=ae/b=fh/(bc)\). We have \(h>b,\ f>c\), while \(b>S/2\) and \(bdg=fh<S^2\) give \(d<2S/g\). Thus \(1<z<2g/(g-2)<3\). Expanding
\[
 z=(1-z/a+z/e)(1-z/d+z/g)<(1+z/e)(1+z/g)
\]
gives \(z-1<3z/g\), whence \(z<g/(g-3)\) and
\[
 g(z-1)<z(2+z/g)<\frac{10000}{9997}\left(2+\frac1{9997}\right)<100/49 .
\]
Since \(Y-I=ae-dg-k=k(z-1)\) is a positive integer and \(Nk<(e-g)^2\), this proves the claim.

Write \(e-g=p^2A_0B_0,\ g=p(e-g),\ N=pB_0\). In order, use these substitutions.
\[
\begin{array}{c|c|cc|cc}
 &\text{condition}&A_0&B_0& U\ \text{at least}& V\ \text{at least}\\ \hline
 1&B_0\le A_0&UV&V&1&1/2\\
 2&A_0<B_0\le A_0^2&UV&UV^2&1&1\\
 3&B_0>A_0,\ B_0>A_0^2&U&U^2V&49/100&1
\end{array}
\]
The next table lists the closed lower bounds on \(p,U,V\), the cutoffs and the signs of \(Z_+,Z_-,Z\), in that order. The first four rows use the first dictionary in `near_one.json`. Rows a through f use `near_full.json` in order. Row a uses the coordinates \(e/g,g/N^2,N\), with ranges \([5/4,3/2],[1,\infty),[101,\infty)\), and the direct interval test.
\[
\begin{array}{c|c|c|c|c}
 &\text{case}&(p,U,V)_{\min}&\text{cutoffs}&\text{signs}\\ \hline
 1&1&(25,1,1/2)&(32,9,10)&(+,-,-)\\
 2&1&(8,1,4)&(32,9,10)&(+,-,-)\\
 3&1&(5,1,10)&(32,9,10)&(+,-,-)\\
 4&1&(4,1,20)&(32,9,10)&(+,-,-)\\
 \mathrm a&1&\text{as above}&-&(-,+,+)\\
 \mathrm b&2&(2,1,1)&(64,38,35)&(-,+,+)\\
 \mathrm c&3&(5,49/100,1)&(57,32,20)&(-,+,+)\\
 \mathrm d&3&(2,2,1)&(40,20,18)&(+,-,-)\\
 \mathrm e&3&(2,1,10)&(36,16,14)&(-,+,+)\\
 \mathrm f&3&(2,49/100,80)&(45,22,14)&(+,-,-)
\end{array}
\]
In case 1 we have \(U=A_0/B_0=g/(pN^2),\ V=N/p\), so \(g/N^2=pU\ge2\). For \(p\ge25\) use row 1. For \(p\in[8,25],[5,8],[4,5]\), (L15) gives \(V\ge4,10,20\), respectively. For \(2\le p\le4\) use row a. Row b covers case 2. In case 3 only \(p<5,\ U<2\) remain after rows c and d. Since \(g=(pU)^3V>10000\), we have \(V>10\) if \(U\ge1\) and \(V>80\) otherwise, giving rows e and f.

### Ratios between \(3/2\) and 3

Take \(r=e/g\in[3/2,3]\) and use the following parameters. The first five dictionaries are in `central.json` and the last four in `central_extra.json`. Again the three signs are those of \(Z_+,Z_-,Z\).
\[
\begin{array}{c|cc|cc|c}
 &g&N&p& t_{\min}&\text{signs}\\ \hline
 1&pt^2&t&[1,\infty)&101 &(+,-,+)\\
 2&t^2&pt&[1,2]&100 &(-,+,+)\\
 3&t^2&pt&[2,3]&100 &(-,+,+)\\
 4&t^2&pt&[3,6]&100 &(-,+,+)\\
 5&t^2&pt&[6,12]&100 &(+,-,-)\\
 6&p^6t^2&p^4t&[12,\infty)&1/8 &(+,-,-)\\
 7&p^{12}t^3&p^9t^2&[2,\infty)&1 &(-,+,+)\\
 8&p^4t&p^3t&[5,\infty)&1 &(+,-,-)\\
 9&t&pt&[1/5,10/29]&10000 &(+,-,-)
\end{array}
\]
For the test of \(Z\) in row 5 split the two intervals at \(r=2,\ p=9\). Rows 6 through 8 use reciprocal coordinates for \(p,t\) with cutoffs \((l,l/2)\). The three values of \(l\) are \(12,12,40\) in row 6, all 20 in row 7, and all 12 in row 8. The remaining coordinates use the direct interval test.

Row 1 covers \(N\le\sqrt g\), and rows 2 through 5 extend to \(N=12\sqrt g\). After these, select the first applicable row in the following list.
* If \(N\le2g^{2/3}\), put \(p=N/\sqrt g,\ t=g^2/N^3\) in row 6.
* If \(N\le g^{3/4}\), put \(p=N/g^{2/3},\ t=g^3/N^4\) in row 7.
* If \(N\le g/5\), put \(p=g/N,\ t=N^4/g^3\) in row 8.

For \(N>g/5\), use \(2N-2<NM=g-(g^2+N)/e<2g/3\) by (L15). Then \(N<g/3+1<10g/29\), giving row 9 with \(p=N/g,\ t=g\).

### Ratios greater than 3

It remains to exclude \(r=(e-g)/g>2\). In this subsection put \(w=N,\ t=g/N\), so \(g=tw\). From \(g=Ni+\beta,\ i\ge2\), we obtain \(w<g/2\). Moreover
\[
 151\le\beta=\frac{g^2+w}e-w\delta
 <\frac{g^2+w+wg}e<\frac{3g^2+g}{2e}.
\]
This implies \(r<g/100\). It suffices to cover the closed region
\[
 r\ge2,\qquad t\ge2,\qquad w\ge100,\qquad tw\ge10000,\qquad tw/r\ge100 .
 \tag{L16}
\]

We now use the fact that \(\zeta=Wa\) is the smaller root, so \(0<\zeta<A/2\). Write \(WI(a)=\alpha\zeta+\gamma\), where \(\alpha=g-1,\ \gamma=gW-n'\). Then \(WI(c)=\alpha(A-\zeta)+\gamma>0\). Start with \(W^{m_0}F(a)=P_1\zeta+Q_1\) as above, and \(U_1=0,\ V_1=W^{m_0}\). For each of the two pairs \((P_1,Q_1),(U_1,V_1)\), apply the same number of iterations of
\[
 (P,Q)\longmapsto
 \big(\gamma P-\alpha Q,\ (\alpha A+\gamma)Q+\alpha BP\big).
 \tag{L17}
\]
This is multiplication by \(WI(c)\) followed by reduction using \(\zeta^2=A\zeta-B\). With the updated coefficients the verifier checks strict positivity of
\[
 Q_1,\qquad 2Q_1+AP_1,\qquad V_1-Q_1,\qquad 2(V_1-Q_1)+A(U_1-P_1).
 \tag{L18}
\]
Hence both \(P_1\zeta+Q_1\) and \((U_1-P_1)\zeta+V_1-Q_1\) are positive at the endpoints \(0,A/2\), and therefore throughout the interval. Dividing by the common positive factor proves \(0<F(a)<1\), which is impossible.

The file `b2_proof.json` has 79 records. Each gives the iteration count in (L17), four triples of degree cutoffs for (L18), and the polynomial dictionary. The first three numerical fields of the key give the base point \((R,T_0,H_0)\) of \((r,t,w)\). A weight \(ijk\) assigns to its parameter \(q\ge1\) the three multipliers \(q^i,q^j,q^k\), applied to the corresponding coordinates. The prefix of the key selects three weights.
\[
\begin{array}{c|ccc@{\quad}c|ccc}
 \mathrm{A0}&010&011&111&\mathrm{A1}&010&110&111\\
 \mathrm{A2}&110&111&211&\mathrm{D0}&013&113&001\\
 \mathrm{B0}&011&012&112&\mathrm{B1}&011&111&112\\
 \mathrm{B2}&111&112&211&\mathrm{B3}&112&211&312\\
 \mathrm{C0}&012&013&113&\mathrm{C1}&012&112&113\\
 \mathrm{C2}&112&113&312&\mathrm{C3}&113&312&413\\
 \mathrm{D1}&113&413&103&\mathrm{D2}&413&103&101\\
 \mathrm{D3}&113&103&114&\mathrm{D4}&103&114&105\\
 \mathrm{D5}&114&105&001&&&&
\end{array}
\]
For a prefix starting with X, the first weight is 100, and the next six digits give the remaining two weights. The last field specifies an upper bound \(L\) on the first parameter, with `3d2` denoting \(3/2\), for example. The verifier substitutes \(e=(1+r)tw,\ g=tw,\ N=w\) in (L18), applies the weights and uses the reciprocal sign check described above. On a bounded coordinate the substitution for the reciprocal is \((1+u/L)/(1+u)\), with its finite endpoint checked separately. All four tests pass for every record.

### Exact verification of coverage

We include the coverage algorithm so that checking the 79 ranges does not require a manual case split. In coordinates \(v=(\log r,\log t,\log w)\), each chart is an intersection of closed half-spaces. For each of its three weight vectors, take the cross product \(h\) of the other two and choose its sign so that the dot product \(d\) with the selected vector is positive. All these determinants are nonzero. Writing \(v_0\) for the logarithm of the base point, we obtain \(h\cdot(v-v_0)=d\log q\) for the corresponding parameter. Thus \(q\ge1\) and, when present, \(q\le L\) are linear inequalities.

It suffices to test the complement away from the boundary planes. Indeed, the finite union of charts is closed, and (L16) is a convex polyhedron in logarithmic coordinates with an interior point, for example the point corresponding to \((3,200,200)\). Any missed point could be moved slightly towards this interior point while staying outside the union. A small open ball would then also be missed, and finitely many planes cannot fill it.

Starting with the strict inequalities of (L16), subtract each chart in turn. Partition the part outside a chart according to its first violated inequality, ignoring boundary planes. Test each resulting open cell by Fourier--Motzkin elimination. For a variable being eliminated, require every lower bound to be strictly smaller than every upper bound. One-sided bounds impose no further condition. Every inequality has the form \(h\cdot v>\log q\) with integral \(h\) and positive rational \(q\). Positive integer combinations require only multiplication and exponentiation of rational numbers. A zero left side gives the test \(q<1\). This calculation leaves no open cell.

The region (L16), the two smaller ratio ranges and the preliminary exclusions together rule out \(g<e<a\). \(\square\)

**Verification commands.** Run with assertions enabled in the directory containing the coefficient files. The first six commands use the Python standard library. The last two use Python 3.12 with python-flint 0.9.0.

    python -B rows_nbound.py 100
    python -B rows_beta.py 150
    python -B near_range.py
    python -B near_full.py
    python -B central_check.py
    python -B central_extra.py
    python -B b2_verify.py
    python -B b2_cover.py

The auxiliary polynomial module for the middle and near ranges is `factors_poly.py`. The coefficient files are `near_one.json`, `near_full.json`, `central.json`, `central_extra.json` and `b2_proof.json`.

## Common tools when \(a<g\)

We now have \(e>d\) since \(e/g>d/a\). In particular \(f<c,\ h<b\) and
\[
 0<\zeta=ae/b=dg/c=fh/(bc)=m/k<1,\qquad J>0,\quad x\ge1.
\]
Put
\[
 L=g-a-(a+1)x,\quad H=a+x,\quad r=ax+L,\quad p=r+x,\quad U=(e-H)/x .
\]
Since \(0<x<\min(e-a,g-a)\), both \(U\) and \(r\) are positive. Direct substitution gives
\[
 \begin{aligned}
 g&=H+r,\quad b=p(1+U),\quad h=pU,\quad f=r(1+U),\\
 e&=H+xU,\qquad d=rU/g,\qquad m=aH-LU .
 \end{aligned}
\]
In particular \(U>d>a\). The parameter \(U\) is rational and need not be integral. If \(L<0\), then \(m>U>d\), impossible. If \(L>0\), then \(L<H\).

### Excluding zero remainder

For \(L=0\) we have \(m=aH,\ e=H+dg/a,\ b=(a+1)(e-a)\). By \(mb=kae\),
\[
 D=(a+1)H-k=\frac{a(a+1)H}{e}\in\mathbb Z_{>0}.
\]
Substitution gives
\[
 d=g+a(a+1)-D,\quad Ddg=(a(a+1)-D)m,\quad a^2-Dg=\frac{a(a^2+Dx)}d>0.
\]
Thus \(D<a,\ Dx<a\). Since \(d>a+m=a(a+x+1)\), the last expression is less than \(a\). It equals \(a[a-D(x+1)]-Dx\), hence \(a=D(x+1)+1\) and \(a^2-Dg=D+1\). Now
\[
 d=a+\frac{(a^2-1)(D+1)}D-D<2a^2+a,\qquad D+1>\frac{a^2}{2a+1}>\frac a2-\frac14 .
\]
It follows that \(a\le2D+2\), so \(x=1\) or \((D,x)=(1,2)\). As \(a\mid dg\), we need \(a\mid x(x-D)\). This excludes the latter and leaves \(D=1,a=3\) in the former. Then \(d=18\) contradicts \((D+1)d=a(a^2+Dx)\). We have proved \(1\le L<a+x\).

### A quadratic and a test for integer values

With \(t=d/r=U/g\) the equation \(mb=kae\) becomes
\[
 \begin{aligned}
 At^2-Bt-C&=0,\quad M=Lgp+axr,\quad A=Mg,\quad C=aHg,\\
 B&=(aH-L)pg-axr+a^2(xg-r).
 \end{aligned}
\]
Here \(B>0\) whenever \(a\ge2\), since \(aH-L>x,\ g>a,\ xg>r\). We use this sign test only when that condition holds. The following five expressions are integers at any solution.
\[
 \begin{aligned}
 K&=J=(r+Lg)t-a(H+1),\qquad W=aK-m=(a+1)K+a-rt,\\
 C_0&=(L-x^2)t+xK,\qquad h_0=a^2-mL+Wx,\\
 Q_0&=(W^2-(K-W)h_0)/a .
 \end{aligned}
\]
Indeed \((L-x^2)t=H+(x+1)d-e\). Modulo \(a\) we have \(W\equiv-m,\ K-W\equiv d,\ h_0\equiv-mg\), giving numerator \(m^2+dmg=mae\) modulo \(a\). The coefficient dictionaries for this quadratic use the letters `a,x,L,K,W,C,h,Q` for \(a,x,L,K,W,C_0,h_0,Q_0\), respectively. Juxtaposition means multiplication and the empty key means 1.

For such a polynomial \(F\), set \(s=At\), so \(s^2=Bs+AC\) and the other root \(s'\) is negative. Put \(D=A^n a^q\) with \(q\) the largest power of \(Q_0\) occurring and \(n\) the degree bound in \(t\) after clearing \(a^q\). Reduce to \(DF=P_0s+R_0\). Define
\[
 U_0=DR_0,\quad V_0=DBP_0,\quad Z=R_0(R_0+BP_0)-AC P_0^2 .
\]
If \(U_0,-V_0,Z,U_0-Z\) are all strictly of the same sign, \(P_0,R_0\) have opposite signs. Because \(Z=(P_0s+R_0)(P_0s'+R_0)\), we obtain
\[
 0<|F|=\frac{|Z|}{D|P_0s'+R_0|}\le |Z/U_0|<1.
\]
This contradicts integrality. The strict sign of \(Z\) excludes a zero value of \(F\).

One implementation divides all four tests by \(A^n>0\). For \(a^q F=\sum c_i t^i\), start with \(P_0=0,R_0=c_n,Z_0=c_n^2\). After \(\ell\) steps \(Z_\ell\) denotes the product of the current polynomial at \(s/A,s'/A\) times \(A^\ell\). Inserting a coefficient \(c\) on the left by \(G\mapsto c+tG\) updates the quantities simultaneously by
\[
 P_1=BP_0+R_0,\qquad R_1=AC P_0+A^{\ell+1}c,\qquad
 Z_{\ell+1}=c(R_1+AC P_0+BP_1)-C Z_\ell.
\]
The final four tests are \(a^qR_0,-a^q BP_0,Z_n,a^qR_0-Z_n\), using \(P_0,R_0\) for the updated pair. This recurrence follows from the sum and product of the two roots.

### How the sign checks work

A row of three exponent vectors specifies a monomial change of coordinates. For example \(211\) means that the corresponding coordinate \(w\) contributes factors \(w^2,w,w\) to \(a,x,L\). Multiply these contributions and any listed base point componentwise. Remove positive monomial factors. For \(w\ge l>0\), division by its highest power leaves a polynomial in \(X=l/w\), up to fixed positive denominators. If a degree cap is used, discard positive terms exceeding any cap and lower each exponent of a negative term to its cap if larger. Since \(0<X\le1\), the new polynomial is a lower bound. Signs are chosen before this operation. The caps and the finite coefficient dictionaries are supplied with the indicated verifiers.

For \(b\le X\le1\), use \(X=(1+bu)/(1+u)\), clearing the denominator to the degree in this variable. Require nonnegative coefficients and strictly positive constant. If \(b\) is included, check the coefficient of the full degree as well. In several variables all combinations of included endpoints are checked. For \(b=0\) and \(X>0\), \(u\) is finite. Some checks reverse the variable, with the corresponding endpoint conventions. An equivalent direct test on a half-line uses translation by the lower endpoint and nonnegative coefficients with positive constant. These are sufficient conditions at all points of the regions, including their specified faces. Polynomial discovery used numerical sampling and lattice reduction. Neither operation enters verification.

### The diagonal and a finite check without a bound on \(a\)

When \(d>g\), put \(Y_*=-Y\). Then \(0<Y_*<d-g\) since \(0<e-d<c\). In this order
\[
 L(1+dg/r)=aH+L-m=a^2+g-d+Y_*<a^2.
\]
In particular \(Ld<a^2,\ (x+1)L<a\). We will use \(Y_*=-Y\) on the diagonal also for \(d<g\), when \(d-g<Y_*<0\).

Suppose \(L=x^2\). Put \(k_0=x+1,\ Z_0=x^2+x+1,\ H_0=k_0 Z_0+x-1\). Then
\[
 g=k_0H,\quad e=H+k_0d,\quad Y_*=Z_0(d-g)-H(H-H_0).
\]
For \(d<g\) this gives \(H<H_0\), or \(a<k_0 Z_0-1\). For \(d>g\) we have \(H>H_0\). In that case the equation \(mb=kae\) gives
\[
 \begin{aligned}
 M_0d^2-B_0d-C_0'&=0,\qquad M_0=k_0(Z_0H+x^2),\\
 B_0&=k_0(aH-x^2)(H+1)-aH+a^2k_0,\qquad C_0'=ak_0H^2.
 \end{aligned}
\]
Thus \(s_0=C_0'/d=M_0d-B_0\) is a positive integer satisfying \(p_0(s_0)=0\), where \(p_0(s)=s(s+B_0)-M_0C_0'\). Set \(z=k_0 Z_0(H-1)-x>0\). Expansion gives
\[
 p_0(z+1)=(H-H_0)[k_0H^2+(x^3+2x+1)H-H_0]>0 .
\]
As a polynomial in \(H\), \(p_0(z)\) is quadratic with strictly negative quadratic and linear coefficients (see `factors_check.py`). At \(H=H_0\), \(z+1\) is the unique positive root, so \(p_0(z)<0\) there and for all larger \(H\). This places \(s_0\) strictly between consecutive integers. Hence the diagonal is impossible in the order \(d>g\).

**Finite check.** For either order of \(d,g\), there is no solution with \(1\le x,L\le200\). The following details explain `pair_bound.py 200`. For a fixed \(a,x,L\), the unique positive root \(U\) must be rational and satisfies
\[
 M U^2-[a^2((g-1)p+x)+xag^2-M]U-aHg^2=0 .
\]
Check the square discriminant, integrality of \(d,h,xU\), and the original equations and distinctness. The diagonal now only needs the finite bound above.

Off the diagonal let \(v=\gcd(g,H)=\gcd(g,r)\), \(E=g/v,\ R=r/v,\ \alpha=\gcd(x,R),\ P_0=R/\alpha,\ \mu=x/\alpha\). Since \(xU=xdE/R\) is integral and \(E,R\) are coprime, write \(d=P_0n\). Then
\[
 S=E[v+n(vP_0+\mu)],\qquad e=H+n\mu E .
\]
As \(E\mid S,\ E\mid ace\), we have \(E\mid aP_0nH\). Coprimality with \(P_0,H/v\) implies \(E\mid avn\). Write \(l=x+L,\ k_0=x+1\). From \(g=k_0a+l\) we obtain \(E\mid vnl\), and \(\alpha\mid l,\ \gcd(\alpha,E)=1\). Hence
\[
 V=v^3l,\qquad j=\frac{Vd}{gr}=\frac{vnl}{\alpha E}\in\mathbb Z_{>0}.
\]
We have \(v\mid L-x^2,\ U=jg^2/V,\ LU<aH\). As \(g^2\ge4Hr>4axH\), \(1\le j<V/(4xL)\). For fixed \(v,j\), substituting in \(mb=kae\) gives
\[
 0=aHV^2+jV[(aH-L)pg-aHr+a^2xg]-j^2g^2[Lpg+axr].
\]
This polynomial in \(a\) has degree at most four and nonzero constant \(-Lj l^2(V+j l^2)\).

For efficiency put \(J_0=V/[k_0(k_0L+x)]\). Since \(m=\zeta(d-a)\),
\[
 j=\frac{Va(H+\zeta)}{g(gL+\zeta r)},\qquad
 gL+\zeta r=(k_0L+x)a+L(l+\zeta)-(1-\zeta)xa.
\]
The last two terms combined lie strictly between 0 and \(L(l+1)\) since \(\zeta=a(H+xU)/[p(1+U)]>ax/p\) gives \((1-\zeta)xa<l\). Bounding the two denominator factors separately yields
\[
 J_0\left(1-\frac{2(l+1)}{k_0 a}\right)
 <\frac{J_0}{(1+(l+1)/(k_0a))^2}<j<J_0(1+k_0/a).
\]
For any positive cutoff \(A_0\), check all \(a<A_0\) with \(v\mid a+x\) directly. For \(a\ge A_0\) the outer inequalities evaluated at \(A_0\) bound all \(j\). The chosen cutoff merely balances running times.

For primes not dividing \(V\) the program tabulates the possible residues of \(j/V\) by trying all residues of \(a\) in the equation divided by \(V^2\). Every surviving quartic is reconstructed, times 24, by forward differences at \(0,1,2,3,4\). Check \(A_0\) and reject larger roots when the translated coefficients are all of one weak sign. Otherwise for leading coefficient \(c_n\) every root has magnitude at most \(1+\max_{i<n}|c_i/c_n|\) by the geometric series bound. Recursively partition this integer interval by the sign of the forward difference, which has smaller degree. On the resulting monotone pieces binary search locates zeros and sign changes. Constant polynomials terminate the recursion. The program tests 141762914 direct candidates and 141775312 values of \(j\), with 2427968 after sieving and no surviving integer roots or valid grids. Interpolation and root-finding checks are in `pair_test.py`. Henceforth \(\max(x,L)>200\).

## The order \(a<g<d\)

Here \(Y_*=-Y>0,\ K=x+Y_*\ge x+1\). Recall \(L(1+dg/r)<a^2\). As \(d>g\), we have \(a^2r>L(g^2+r)\), which gives, on dropping a positive \(L^2\) from the right,
\[
 xa^2[a-(x+2)L]> L[x+2(x+1)(x+L)]a+L(x+L)^2 .
\]
If \(a\le(x+2)L+1\) the left side is at most \(xa[(x+2)L+1]\), too small since \(2L(x+1)(x+L)-x[(x+2)L+1]=x^2L+2L^2(x+1)-x>0\). Thus \(a\ge(x+2)L+2\).

### A restriction above the diagonal

Suppose \(L>x^2\). We claim
\[
 L\ge x^2+x+2,\qquad a<(x+3)L^2 .
\]
Use \(F_0=1+gt,\ M=Lpg+axr\). The quadratic for \(t\) gives
\[
 MF_0^2-B_*F_0-C_*=0,\qquad
 B_*=(aH+L)pg+ax(r+ag)-a^2r,\quad C_*=a^2(r+ag).
\]
With \(j=(L-x^2)t\), the following integer is linear in \(t\).
\[
 \begin{aligned}
 T_*&=xd-(g+x)K+H-j+L=G-W_*t,\\
 G&=(g+x)a(H+1)+H+L,\qquad W_*=g[r+L(g+x)]+L-x^2>0.
 \end{aligned}
\]
Let \(V=(x+2)L+2x+1,\ Z_i=W_*+g(G-V-x+i)\) for \(i=0,1\), and
\[
 R_i=(MZ_i^2-B_* Z_iW_*-C_*W_*^2)/g .
\]
Polynomial division is exact. We have \(G>V+x\) by the lower bound on \(a\), so \(Z_i/W_*>0\). The quadratic has a unique positive root. Thus \(R_i\) has the sign of \(Z_i/W_*-F_0\), which is the sign of \(T_*-(V+x-i)\).

For \(u,v,w\ge0\) the following substitutions give nonnegative coefficients and a positive constant, checked by `factors_cert.py`. Put \(a_0=(x+2)L+2\).

| Test | \(x\) | \(L\) | \(a\) | Terms |
|---|---|---|---|---|
| \(R_1\) | \(1+u\) | \(x^2+1+v\) | \(a_0+w\) | 547 |
| \(-R_0\) | \(1+u+v\) | \(x^2+1+v\) | \(a_0+w\) | 1058 |
| \(-R_0\) | \(1+u\) | \(x^2+x+1\) | \(a_0+w\) | 103 |
| \(-R_0\) | \(1+u\) | \(x^2+x+2+v\) | \((x+3)L^2+w\) | 931 |

The first row gives \(T_*>V+x-1\). Each other row gives \(T_*<V+x\), impossible for an integer. The second covers \(1\le L-x^2\le x\), the third \(L-x^2=x+1\), and the fourth gives the asserted bound on \(a\).

### The case \(x=1\)

The diagonal is impossible and the finite check gives \(L>200\). We have \(a<4L^2\) and \(a>4L\) since \(L<aHr/g^2\le a/4\). Put \(m_0=r+Lg,\ K_0=a(a+2)\). For \(4L\le a\le7L\), substitution of \(a=7u+4v,\ L=u+v\) in
\[
 A(K_0+2)^2-B(K_0+2)m_0-Cm_0^2
\]
gives 27 positive nonzero coefficients, including pure powers in both variables. This implies \(t<(K_0+2)/m_0\), contradicting \(K=m_0t-K_0\ge2\).

For \(7L<a<4L^2\) use the two polynomials in `factors_pair_1.json` in the integers \(a,L,d,j,K,T_*\), using the letter `T` for \(T_*\). Write each as \(\sum_{i=0}^7 c_i t^i\). To obtain its value \((U_i t+V_i)/D\), start with \((c_7,c_6,1)\) and for \(l=5,\ldots,0\) apply \((U,V,D)\mapsto(BU+AV,CU+ADc_l,AD)\). Thus \(D=A^6\). Put
\[
 N_i=(AV_i^2+BU_iV_i-CU_i^2)/D,\qquad R_*=(U_1V_2-U_2V_1)/D .
\]
The same verifier checks exact division and the strict positivity of
\[
 U_1,\ -U_2,\ -V_1,\ V_2,\ -AV_1\pm N_1,\ AV_2\pm N_2,\ R_* .
\]
It uses \(s_1=7+u,\ L=(640+s_1+v)/8,\ a=s_1L\), valid since \(s_1=a/L<4L\) and \(L\ge160\) give \(u,v\ge0\). After clearing positive denominators the coefficients are nonnegative with positive constants. For the other root \(t'<0\),
\[
 A(U_i t+V_i)(U_i t'+V_i)=D N_i,\qquad |U_i t'+V_i|>|V_i|.
\]
Hence both integer values have magnitude less than one and both vanish, contradicting \(R_*>0\). Therefore \(x\ge2\).

### A strengthened lower bound

If \(x\ge14\) and \(L\ge x\), then \(a>(x+5/2)L\). Indeed \(D_1=x+1+a(H+1),\ D_2=r+Lg\) satisfy \(D_1/D_2\le t\) since \(K\ge x+1\). Hence \(A D_1^2-BD_1D_2-CD_2^2\le0\). Substitute \(a=(x+2+b)L,\ x=14+u,\ L=x+v,\ b=w/(2+2w)\) into this polynomial and multiply by \((2+2w)^6\). All 588 nonzero coefficients are positive, including the constant and the pure \(w^6\) coefficient, as checked in `n2_effective.py`. This rules out \(0\le b\le1/2\), including its upper endpoint.

### Below the diagonal

The following 14 dictionaries are in `n2_effective.json`, checked by `n2_effective.py`. In each case the four common tests \(U_0,-V_0,Z,U_0-Z\) have the indicated strict sign. Set \(H_1=xL/a\), so \(0<H_1<1\).

When \(L\le x\), we have \(x\ge201\). For \(1\le L\le9\) use F1, F2, F3 on the successive triples \(1,2,3\), \(4,5,6\), \(7,8,9\), with signs \(-,+,-\). For each fixed \(L\) substitute \(x=201(1+u),\ a=xL(1+v)\). The signed polynomials have nonnegative coefficients and positive constants. For the rest use \(X=L/x,\ Y_1=1/L\).

| Dictionaries | Upper bounds on \(X,Y_1\) | Range of \(H_1\) | Signs |
|---|---|---|---|
| A1 | \(1,1/100\) | \((0,1]\) | \(-\) |
| A2 | \(1/2,1/50\) | \((0,1]\) | \(+\) |
| A3, A4 | \(1/4,1/20\) | \((0,1/2], [1/2,1]\) | \(-,-\) |
| A5, A6 | \(1/10,1/10\) | \((0,1/2], [1/2,1]\) | \(-,+\) |

Use these rows respectively for \(L\ge100,\ 50\le L<100,\ 20\le L<50,\ 10\le L<20\). The bounds on \(X\) follow from \(x\ge201\) and \(L\le x\).

For \(x<L<x^2\) we have \(L>200,\ x\ge15\). Put \(u=L/x,\ v=x^2/L,\ X=1/u,\ Y_1=1/v\). Then \(x=uv,\ L=u^2v\).

| Row | Range of \(u\) | Upper bounds on \(X,Y_1\) | Sign |
|---|---|---|---|
| B1 | \((1,2)\) | \(1,1/50\) | \(+\) |
| B2 | \([2,4)\) | \(1/2,1/12\) | \(+\) |
| B3 | \([4,8)\) | \(1/4,1/3\) | \(-\) |
| B4 | \([8,10)\) | \(1/8,1/2\) | \(-\) |
| B5 | \([10,\infty)\) | \(1/10,1\) | \(-\) |

The first four rows use \(v>200/u^2,\ H_1\le1\). In B5 the third coordinate is \(H'_1=H_1(1+5XY_1/2)\le1\) by the strengthened bound. To see the coefficient tests explicitly, \(a^ix^jL^k\) has powers
\[
 (-i-j,-2i-j-k,-i)\quad\text{or}\quad(-3i-j-2k,-2i-j-k,-i)
\]
in \(X,Y_1,H_1\) for A or B respectively. Remove negative powers, rescale to unit intervals, and use caps \((35,15,16)\) or \((20,20,22)\) as above. In B5 substitute \(H_1=H'_1/(1+5XY_1/2)\) after taking the lower bound and clear the positive denominator. The coefficient tests include both faces of each split at \(H_1=1/2\). This completes \(L<x^2\).

### Above the diagonal with \(2\le x\le24\)

Let \(n=\max(201,x^2+x+2)\). We proved \(L\ge n,\ x+2<y=a/L<(x+3)L\). For each \(x\) the file `b3_small.json` gives successive rows \((u,v,k,F)\). Here is a variant of the sign test. Write \(DF=P_0s+T_0,\ D(1-F)=R_0s+S_0\) using \(s=At\). Apply the update
\[
 (P_i,T_i)\longmapsto(BP_i+T_i,AC P_i)
\]
to both pairs \(k\) times. This is multiplication by \(s\). Thus \(Ds^k F=P_k(s-B)+P_{k+1}\) and \(Ds^k(1-F)=R_k(s-B)+R_{k+1}\). Since \(s-B>0\), strict positivity of \(P_k,P_{k+1},R_k,R_{k+1}\) puts the integer \(F\) in \((0,1)\).

For \(v>0\), substitute \(a=yL,\ y=(u+vz)/(1+z),\ L=n(1+w)\) with \(z,w\ge0\). Clear \((1+z)\) to the degree in \(a\) and include the endpoint \(y=v\). The intervals start at \(x+2\) and meet consecutively. The last row has \(v=0,\ u=(x+3)n\). Use \(y=u(1+z),\ L=n(1+z)(1+w),\ a=yL\), covering \(y\ge u,\ L\ge y/(x+3)\). The program `b3_small_check.py` verifies all intervals and the four strict tests in each of 87 rows.

### Above the diagonal with \(x\ge25\)

Put \(\lambda=L/x^2,\ \tau=a/(xL),\ \tau'=\tau/(1+5/(2x)),\ b_0=x/\tau\). We know \(\lambda,\tau'>1\). The following 13 rows in `n2_ceff.json` use the four common tests. The second and third coordinates in the table are given by their ranges.

| Row | \(\lambda\) | Second | Third | Sign |
|---|---|---|---|---|
| C1 | \([1,4]\) | \(x\ge25\) | \(\tau'\ge1\) | \(+\) |
| C2 | \([4,8]\) | \(x\ge25\) | \(\tau\ge1\) | \(+\) |
| C3 | \([8,16]\) | \(x\ge25\) | \(\tau\ge25\) | \(+\) |
| U1 | \(\ge8\) | \(x\ge25\) | \(1\le\tau'\le3/2\) | \(+\) |
| U2 | \(\ge8\) | \(x\ge25\) | \(3/2\le\tau\le5/2\) | \(-\) |
| U3 | \(\ge8\) | \(x\ge25\) | \(5/2\le\tau\le7/2\) | \(+\) |
| U4 | \(\ge8\) | \(x\ge25\) | \(7/2\le\tau\le9/2\) | \(-\) |
| U5 | \(\ge8\) | \(x\ge25\) | \(4\le\tau\le5\) | \(+\) |
| T1 | \(\ge8\) | \(\tau\ge12\) | \(1\le b_0\le2\) | \(-\) |
| T2 | \(\ge8\) | \(\tau\ge8\) | \(2\le b_0\le3\) | \(+\) |
| T3 | \(\ge8\) | \(\tau\ge5\) | \(3\le b_0\le5\) | \(+\) |
| D | \(\ge8\) | \(b_0\ge5\) | \(\tau/b_0\ge1\) | \(-\) |
| E | \(\ge8\) | \(\tau\ge5\) | \(b_0/\tau\ge1\) | \(-\) |

If \(\lambda\ge8,\ \tau\le x\), then \(b_0\ge1\). Use U for \(\tau\le5\), T for \(1\le b_0\le5\) since \(\tau\ge25/b_0\), and D or E when both are at least 5. Together with C1 and C2 this covers \(\tau\le x\). When \(\tau>x\) we have \(\tau>25\), and C1 through C3 cover \(\lambda\le16\). The program `n2_ceff.py` uses reciprocal coordinates and the coefficient rule above. In the two primed rows it first bounds the polynomial in the unprimed reciprocal coordinate and then substitutes \(1/\tau=(1/\tau')/(1+5/(2x))\), clearing a positive power of the denominator.

It remains to cover \(\lambda\ge16,\ \tau\ge x\). The last nine rows use `b3_large.json` and `b3_large_check.py`.

For \(x\le\tau\le x^2\), put \(w=x^2/\tau,\ v=\tau/x\). We have \(wv=x\ge25,\ w,v\ge1\). Take the four triples of lower bounds on \((\lambda,w,v)\)
\[
 (8,1,8),\quad(8,3,4),\quad(8,6,2),\quad(16,12,1).
\]
The next \(w\) threshold times the preceding \(v\) threshold is 24, so the rectangles overlap as required. The exponent vectors in this order are \(101,412,512\).

For \(\tau\ge x^2\), let \(Y_1=\tau/x^2,\ Z_1=L/\tau\). Then \(Y_1\ge1,\ Z_1>x/(x+3)\ge25/28,\ Y_1 Z_1=\lambda\ge16\). Use \(x\ge25\) and the following lower bounds on \((Y_1,Z_1)\).
\[
 (1,128/25),\quad(9/4,512/225),\quad(81/16,2048/2025),\quad(8,1).
\]
Each next first threshold times the preceding second threshold is at most 16, so the rows cover \(Z_1\ge1\). The exponents for \((Z_1,Y_1,x)\) are \(101,201,512\). For \(Z_1\le1\) use \(Y_1\ge16,\ x\ge25,\ 111/125\le Z_1\le1\) with exponents \(201,512,101\), in that order. The coefficient test includes \(Z_1=1\). All nine rows have the four required strict signs. This finishes the order \(a<g<d\).

## The order \(a<d<g\)

**Proposition.** In this order, a solution must satisfy
\[
 11\le J<x<a,\qquad 1\le L<a,\qquad
 \frac{a+x}{L}>\frac da>\frac{J+\sqrt{J^2+4}}{2}.
\]
In particular, \(L<2a/11\). We prove these restrictions without imposing an upper bound on the row sum.

We use the normalization and the definitions of \(k,m,J,x=I,Y,L,W\) from the common reduction. The common reduction gives \(x,L\ge1\). We prove \(a\ge301\) below. The argument includes \(L=x^2\).

### Basic identities

Here \(e>g>d>a\). Put \(\zeta=ae/b=dg/c=fh/(bc)=m/k\). Since \(f<c\) and \(h<b\), we have \(0<m<k\). Also \(Y=(e-d)(g-d)/c>0\), so \(0<J=x-Y<x\). Write \(\delta=f-ae=g-d-Y\). From \(fh=ace\) we get \(\delta h=ae(g-d)>0\), and \(h=(a+1)e+\delta-g\) gives
\[
 e(\delta-aY)=\delta(d+Y)>0.
\]
Consequently \(\delta>a\). Using \(mb=kae\) and \(b=(a+1)e+\delta-a\) yields
\[
 eW=m(g-d-Y-a)>0,\quad m=aJ-W,\quad d=a+(a+1)J-W.
\]
The identity
\[
 \zeta=(1-\zeta/a+\zeta/e)(1-\zeta/d+\zeta/g)
\]
follows by multiplying \(f/b\) by \(h/c\). Since \(0<\zeta<1\), we have \(\zeta>(1-\zeta/a)(1-\zeta/d)>0\). Hence
\[
 R=mkad-(ka-m)(kd-m)=k(am-Wd)-m^2>0.
\]
It follows that \(0<W<am/d<a\) and \(m>a/2\), since \(m\le a/2\) would give \(W\ge a/2\).

The definition of \(x\) and \(mb=kae\) give the integer
\[
 j=m(g-a)-kax=mL-Wx=\frac{a^2m(g-a)}{dg+m},\qquad 0<j<\frac{a^2m}{d}.
\]
Thus \(mL=j+Wx<am(a+x)/d\), proving \((a+x)/L>d/a\). We record two further inequalities for later use. Since \(g-a>(a+1)x\) and \(m<d\),
\[
 L>\frac jm=\frac{a^2}{d+(ad+m)/(g-a)}>\frac{a^2}{d(1+1/x)}.
\]
Also \(mL=Wx+j\) implies \(x/L<m/W\).

To eliminate \(g\), let
\[
 D_*=d^2(ka-m)+a^2(kd-m)-R,\quad A_*=a^2(ad+m),\quad V_*=a^2m-dj .
\]
Expanding the identity for \(\zeta\) and using \(ae=dg+m\) gives
\[
 R e g=md(ka-m)e+ma(kd-m)g+m^2ad,
 \qquad Rdg^2-mD_*g-m^2d(ad-m)=0.
\]
Temporarily write \(N=ad\) in the next formula only. The positive integer
\[
 \Delta=D_*^2+4Rd^2(N-m)=m\bigl[m(Nk-m)^2+4N^3k\bigr]
\]
must be a square, as \(m^2\Delta=(2Rdg-mD_*)^2\). We have \(V_*=mA_* /(dg+m)>0\) and \(A_*+D_*+R=d^2(ad-m)\). Substitution of \(g=m(A_*-V_*)/(dV_*)\) into the quadratic in \(g\) gives
\[
 V_*(V_*+D_*+2R)=RA_*,\qquad
 Rg=m[d(ad-m)-j-a^3].
\]
Expanding the first identity and dividing by \(d\) yields
\[
 d j^2-\bigl[a^2d(k+J)+amd^2-m^2\bigr]j+a^2 k(a^2 Jd-m^2)=0. \tag{U1}
\]

### Excluding \(a\le300\)

We have \(W<a\). If \(W=a-1\), then \(a\ge2\) and
\[
 am-Wd-(m-J)=(2-a)J-a(a-1)\le0 .
\]
But \(am-Wd>m^2/k=m-J+J^2/k\) by \(R>0\). Thus \(1\le W\le a-2\), in particular \(a\ge3\).

Let \(h_0=a^2-j\). As \(j<a^2m/d,\ d-m=a+J,\ d<(a+1)(a+J)\), we have \(h_0>a^2/(a+1)\), hence \(h_0\ge a\). Using \(m<d<g\) and \(d>(a+1)J\) gives
\[
 a\le h_0=\frac{a^2[(a+J)g+(a+1)m]}{dg+m}
 <\frac{a^2(2a+J+1)}{(a+1)J}.
\]
It follows that \(1\le J<a(2a+1)\).

For every \(3\le a\le300,\ 1\le W\le a-2,\ 1\le J<a(2a+1)\), compute \(m=aJ-W,\ k=m+J,\ d=a+k\). For fixed \(a,W\) the square condition on \(\Delta\) modulo a prime is periodic in \(J\) with that prime as a period. The program `exact_upper.py 300` takes the intersection of the binary masks for the allowed residues, including zero, then evaluates \(R\) and takes the integer square root of \(\Delta\) on survivors with \(R>0\). Of 4049775002 triples, 18128 pass the modular filters, and none has \(R>0\) and square \(\Delta\). From now on \(a\ge301\) in this order.

### Excluding \(1\le J\le10\)

Put \(u=1/a,\ X=d/a,\ \kappa=X-1,\ M=\kappa-uJ=m/a,\ \omega=J-M=W/a\). Then
\[
 \rho=u^3R=\kappa(X^2-JX-1)-u[J\kappa(1+X)+M^2]>0.
\]
This proves \(X>\alpha=(J+\sqrt{J^2+4})/2\) for every \(J\). In the following tests set \(s=X-\alpha>0\). Since \(X^2-JX-1=s(X+1/\alpha)\), we also have \(s>Ju\).

**Finite test for \(3\le J\le10\).** For \(301\le a\le100000\), the program [u2_sieve.py](verification/u2_sieve.py) tests every integer \(1\le W<a\). For each odd prime \(p\le97\) and each \(a\bmod p\), it tabulates the residues \(W\bmod p\) for which \(\Delta\bmod p\) is a square, including zero. Repeating each mask with period \(p\) and intersecting the masks cannot discard any square. For each \(J\) the initial count is \(\sum_{a=301}^{100000}(a-1)=4\,999\,905\,150\). In order from \(J=3\) through \(10\) the respective numbers left after the modular tests are
\[
 19575,\ 23139,\ 20144,\ 30186,\ 18799,\ 22551,\ 25439,\ 22410 .
\]
For every survivor with \(R>0\) the integer square root test fails. This finishes the finite part.

**A root in a short interval.** We now allow all \(a\ge301\) for \(J=1,2\) and all \(a>100000\) for \(3\le J\le10\). Use the local notation
\[
 F=j/a^2,\quad G=g/a,\quad E=e/a,\quad
 B_1=X(\kappa+uJ)+MX^2-u^2M^2,\quad C_1=\kappa(JX-uM^2),
 \qquad h_1=uX,\quad Z=h_1F.
\]
By (U1), \(Z^2-B_1Z+h_1C_1=0\) and \(0<Z<h_1\).
From \(X=1+J+u(J-W)\) we have \(X<12\) and \(1/2<M<\kappa<11\). These bounds imply \(C_1>0\) and \(B_1>X\kappa-121/300^2>2h_1\).
The identity for \(Rg\) and the definitions above give
\[
 \rho G=M[X(X-uM)-1-uF],\qquad E=XG+uM,\qquad
 \kappa x=M(G-1)-F,\qquad uL=G-1-(1+u)x .
\]
We need one more integer, \(Q_0=[W^2-(J-W)(a^2-j)]/a\). Indeed, \(W\equiv-m,\ J-W\equiv d,\ j\equiv mg\pmod a\), so the numerator is congruent to \(m(m+dg)=mae\). In the normalized variables,
\[
 u^2Q_0=u\omega^2-(Ju-\omega)(1-F).
\]

The map \(\phi(z)=h_1 C_1/(B_1-z)\) is increasing on \([0,h_1]\) and fixes \(Z\). The other quadratic root is \(B_1-Z>h_1\), which implies \(\phi(h_1)<h_1\). Iterating from the two endpoints thus brackets \(Z\) with positive denominators. In polynomial form start with \((p_0,q_0)=(0,1)\) or \((h_1,1)\) and use
\[
 p_{i+1}=h_1C_1q_i,\qquad q_{i+1}=B_1 q_i-p_i.
\]

**Integer polynomials.** Each JSON entry is a dictionary of integer coefficients. A key denotes the product of its letters and the empty key denotes 1. In [u2_cert.json](verification/u2_cert.json) and [u2_j310.json](verification/u2_j310.json) the letters `a,d,j,T,e,r,I` represent \(a,d,j,Q_0,e,L,x\), respectively. Substituting the formulas above, clearing denominators and reducing by \(Z^2=B_1Z-h_1C_1\) writes the integer polynomial as
\[
 P=(U Z+V)/D,\qquad D=u^{d_0}(\kappa\rho)^{n_0}h_1^{b_0}>0.
\]
The exponents are obtained by adding the triples below within each monomial and taking the maximum in each coordinate over the dictionary.

| Letters | Powers of \(u,\ \kappa\rho,\ h_1\) |
|---|---|
| `a,d` | \(1,0,0\) |
| `j,T` | \(2,0,1\) |
| `e,r` | \(1,1,1\) |
| `I` | \(0,1,1\) |

For each of the two initial pairs, the verifier checks
\[
 U p_n+V q_n>0,\qquad (D-V)q_n-U p_n>0. \tag{U2}
\]
The reduced expression is affine in \(Z\), so these four inequalities give \(0<P<1\), a contradiction.


**Coverage and signs.** The substitutions below express \((u,s)\) through positive variables \((t,v)\). These variables are local to the tables.

| Type | \((u,s)\) | \((t,v)\) |
|---|---|---|
| A | \((t,tv)\) | \((u,s/u)\) |
| B | \((t^2v,tv)\) | \((u/s,s^2/u)\) |
| C | \((t^2v,t)\) | \((s,u/s^2)\) |
| D and its subdivisions | \((t,v)\) | \((u,s)\) |

For \(J=1,2\), \(X\le 1+J+u\), so \(s<3/5\) by \(\alpha>3/2\) for \(J=1\) and \(\alpha>241/100\) for \(J=2\). Use A if \(s\le10u\). Otherwise, for \(s\le1/10\) use B if \(s^2\le u\) and C if \(s^2>u\). For \(s>1/10\) use D, subdivided when \(J=2\).

| Dictionary | Interval for \(t\) | Interval for \(v\) | \(n\) |
|---|---|---|---:|
| 1A, 2A | \([0,1/300]\) | \([0,10]\) | 21 |
| 1B, 2B, 1C, 2C | \([0,1/10]\) | \([0,1]\) | 21 |
| 1D | \([0,1/300]\) | \([1/10,3/5]\) | 21 |
| 2D0 | \([0,1/300]\) | \([1/10,3/10]\) | 17 |
| 2D1 | \([0,1/300]\) | \([3/10,3/5]\) | 17 |

For \(3\le J\le10\) and \(a>100000\), \(\alpha=J+1/\alpha<11\) gives \(s<1+Ju-1/\alpha<1\). Use A if \(s\le96u\). Otherwise use B if \(s^2\le10u\). In the remaining range \(u<s^2/10\), use C if \(s\le1/256\) and the appropriate D subdivision otherwise. In D0 one has \(u<1/163840<1/150000\). The lower bound in A uses \(s>Ju\).

| Dictionary for each \(J\) | Interval for \(t\) | Interval for \(v\) | \(n\) |
|---|---|---|---:|
| A | \([0,1/100000]\) | \([J,96]\) | 15 |
| B | \([0,1/96]\) | \([0,10]\) | 17 |
| C | \([0,1/256]\) | \([0,1/10]\) | 17 |
| D0 | \([0,1/150000]\) | \([1/256,1/128]\) | 13 |
| D1 | \([0,1/100000]\) | \([1/128,1/64]\) | 13 |
| D2 | \([0,1/100000]\) | \([1/64,1/32]\) | 13 |
| D3 | \([0,1/100000]\) | \([1/32,1/16]\) | 13 |
| D4 | \([0,1/100000]\) | \([1/16,1/4]\) | 13 |
| D5 | \([0,1/100000]\) | \([1/4,1]\) | 13 |

For each left side of (U2), [u2_cert.py](verification/u2_cert.py) and [u2_j310.py](verification/u2_j310.py) substitute \(X=\alpha+s\), reduce by \(\alpha^2=J\alpha+1\), and apply the indicated monomial substitution. Common powers of \(t,v\) are removed since both variables are positive at a solution. For a coordinate on \([b/c,e/c]\) of degree \(d_0\), its \(i\)-th power is then replaced by
\[
 c^{d_0-i}(b+ey)^i(1+y)^{d_0-i}.
\]
This maps \(y\ge0\) to the interval after multiplication by a positive denominator. Its right endpoint corresponds to the leading coefficient. Both coordinates are transformed independently. Every coefficient is strictly positive in all \(4(9+72)=324\) tests. For \(A+B\alpha\), the sign of \(2A+JB+B\sqrt{J^2+4}\) is determined by signs and integer squares. This proves \(J\ge11\).

### A height bound for \(J\)

We prove \(J<5a^{3/2}\). This controls the unbounded range of \(x/(aL)\) below. Only integer polynomial identities and coefficient comparisons are needed for this bound. All symbolic checks in this subsection are implemented in [high_height.py](verification/high_height.py).

Suppose \(J\ge5a^{3/2}\). Set \(b_*=a-W\) and \(\tau=a^2-j-a+1\). The formula for \(j\) gives
\[
 a^2-j=\frac{a^2[(a+J)g+(a+1)m]}{dg+m},\qquad
 \frac{a^2}{a+1}<a^2-j<\frac{a^2(2a+J+1)}{(a+1)J}.
\]
The lower bound follows from \(j<a^2m/d\) and \(d<(a+1)(a+J)\). The upper bound uses \(m<d<g\) and \(d>(a+1)J\). Hence \(\tau\) is a positive integer and
\[
 J<\frac{a^2(2a+1)}{(a+1)\tau-1}.
\]
When \(\tau\ge2\), the last quantity is at most \(2a^2/\tau\), giving \(a>6\tau^2\). For \(\tau=1\) the latter inequality follows from \(a\ge301\).

We also have \(b_*<2a/3\). Otherwise \(W\le a/3\) and \(J>12a\) gives \(m>a(J-1)>2(a+J)\), so \(d<3m/2\) and \(am-Wd>am/2\). The identity for \(eW\) gives
\[
 (am-Wd)g=m[a(d+x-J+a)+W].
\]
Since \(g>(a+1)x\) and \(d+a-J=aJ+b_*+a<a(J+2)\), we get
\[
 x<\frac{2[a(d+a-J)+W]}{a(a-1)}<\frac{5J}{2}.
\]
But then \(1\le L=(j+Wx)/m<(a^2+5aJ/6)/(a(J-1))<1\).

**A cubic and two comparisons.** Regard the left side of (U1) as a polynomial \(q(J)\) at fixed \(a,b_*,\tau\), using \(W=a-b_*,\ j=a^2-a-\tau+1,\ m=aJ-W,\ k=m+J,\ d=a+k\). Define
\[
\begin{aligned}
 G_*&=\tau^3 J-\tau^2 a^2-\tau a(\tau b_*-3\tau+1)
       +\tau^3-2\tau^2-\tau b_*+4\tau-1,\\
 C_*&=(\tau-1)(\tau^2+1),\\
 T_*&=\tau(C_* b_*+aG_*)-2G_*-(6\tau^2-5\tau+1),\\
 Z_*&=[-G_*-\tau^2+(\tau-1)T_*]/\tau^3.
\end{aligned}
\]
Here \(Z_*\) and \((T_*-1)/\tau\) are integer polynomials, as direct division verifies. Write
\[
 T_*=\ell J-N_T,\qquad Z_*=\ell_z J-N_Z,\qquad
 \ell=\tau^3(\tau a-2),\quad \ell_z=a\tau^2-a\tau-2\tau+1.
\]
The two \(N\)'s are independent of \(J\). Put
\[
 Q_T(y)=\ell^3 q((N_T+y)/\ell),\qquad
 Q_Z(y)=\ell_z^3 q((N_Z+y)/\ell_z).
\]
Only the case \(\tau\ge4\) uses \(Q_Z\).

Writing \(q(J+2)=\sum_{i=0}^3 c_i J^i\), the verifier checks \(-c_0,-c_1,-c_2,c_3>0\) throughout the four ranges below. Hence \(q\) has exactly one root above 2 and changes sign there from negative to positive. Indeed \(q(J+2)/J^3\) is strictly increasing from negative infinity to a positive limit on \(J>0\). The verifier also checks the following inequalities.

| Range | Additional inequalities |
|---|---|
| \(\tau=1\) | \(J_0>2,\ q(J_0)<0<q(J_0+1)\), where \(J_0=J-G_*\) is independent of \(J\) |
| \(\tau=2,3\) | \(N_T-1>2\ell,\ Q_T(-1)<0<Q_T(1)\) |
| \(\tau\ge4\) | \(N_T-1>2\ell,\ Q_T(-1)<0,\ N_Z-1>2\ell_z,\ Q_Z(-1)<0<Q_Z(1)\) |

For \(\tau=1,2,3\), substitute \(a=301+u,\ b_*=av/(1+v)\). For \(\tau\ge4\), substitute \(\tau=4+w,\ a=6\tau^2+u,\ b_*=2av/[3(1+v)]\). In each case the variables are nonnegative. Clearing positive denominators leaves only positive nonzero coefficients and a positive constant term for every claimed positive expression. For example, the last row gives \(196,147,98,30\) nonzero coefficients in the four cubic comparisons and \(56,872,40,616,615\) in the five additional tests.

The first row places \(J\) between consecutive integers. The second gives \(|T_*|<1\), contradicting \(T_*\equiv1\pmod\tau\). In the last row both slopes are positive. Thus \(T_*>-1,\ |Z_*|<1\), which forces \(T_*=1+\tau H\) with \(H\) a nonnegative integer and \(Z_*=0\).

**The final two polynomials.** Elimination gives
\[
 C_* b_*=b_H=a[\tau^2-\tau+1-H\tau(\tau-1)]+4\tau-3+H(2\tau-1).
\]
For \(\tau\ge4,\ a\ge6\tau^2\), this right side decreases with \(H\) and is negative at \(H=2\). Thus \(H=0\) or \(1\). For each define
\[
 E_H(a,\tau)=
 \frac{C_*^3 Q_T(1+H\tau)|_{b_*=b_H/C_*}}{(a\tau-2)^3\tau^9}.
\]
Both divisions are exact, and \(E_H\) has degree seven in \(a\) and must vanish.

For \(\tau\ge100\) put \(a=6\tau^2+u,\ \tau=100+w\). In \(E_H\) the nonzero coefficients of \(u^7\) as a polynomial in \(w\) are positive and those of all lower powers of \(u\) are negative, with strictly negative value at \(u=0\). The leading coefficients for \(H=0,1\) are respectively \(\tau^4\) and \(\tau(\tau^2-\tau+1)^2\). Thus there is exactly one positive root in \(u\). Define
\[
 P_0=16\tau^4-48\tau^3+56\tau^2-79\tau+81,\qquad
 P_1=16\tau^3-28\tau^2+5\tau-28.
\]
The substitution \(\tau=100+w\) verifies coefficientwise
\[
 P_H>24\tau^2,\qquad
 4^7 E_H(P_H/4,\tau)<0<4^7 E_H((P_H+1)/4,\tau).
\]
This forces \(P_H<4a<P_H+1\), which is impossible. For \(4\le\tau<100\), the verifier checks both polynomials for each value of \(\tau\). In all 192 cases the coefficients in ascending powers of \(u\) have one sign change from negative to positive after zeros are removed. Doubling the upper endpoint from 1 and then bisecting gives adjacent integers at which the values have strictly opposite signs. No integer root exists. This proves the height bound.


### Certificates in the variables \(a,x,L\)

For the remaining regions we apply the common norm lemma. This subsection specifies the normalization used in the three verification programs. The dictionary letters `a,x,L,K,W,C,h,Q` stand for \(a,x,L,J,W,C_0,h_0,Q_0\), with \(h_0=a^2-j\). Let \(q\) be the maximum number of occurrences of `Q` in a monomial. With \(At^2-Bt-C=0\), write \(a^q F=R_0(t)\) for a dictionary value \(F\), where \(R_0\) has polynomial coefficients in \(a,x,L\). Put \(s=At,\ H=AC\) and let \(s'<0\) be the other root of \(s^2-Bs-H=0\). If \(R_0\) has degree \(n\) in \(t\), the verifier computes
\[
 A^nR_0(t)=P s+T,\quad U=a^qT,\quad V=a^q BP,\quad
 Z=A^n R_0(t)R_0(s'/A).
\]
Here \(B>0\) follows from \(L<a+x\) and \(x\ge1\). Indeed, with \(r=ax+L\),
\(B=(a(a+x)-L)(r+x)g-axr+a^2(xg-r)>0\).
If \(U,-V,Z,U-Z\) have the same strict sign, the norm lemma gives
\(0<|F|\le |Z/U|<1\).

For clarity, [u2_normfast.py](verification/u2_normfast.py) uses Horner's rule. At degree \(\ell\) retain \(P,T,Z\) as above. Starting with \(P=0,\ T=c_n,\ Z=c_n^2\) for the leading coefficient \(c_n\), the step \(R_0\mapsto c+tR_0\) uses
\[
 P_1=BP+T,\qquad T_1=HP+A^{\ell+1}c,\qquad
 Z_1=c(T_1+HP+BP_1)-CZ.
\]
These identities follow from \(s+s'=B,\ ss'=-H\).

Each row of the tables below specifies a base point \((a_0,x_0,L_0)\) and three vectors, written as strings of three digits. For example, 121 means \((1,2,1)\). Taking the vectors as the rows of \(D\), the region consists of
\[
 (a,x,L)_j=(a_0,x_0,L_0)_j\prod_{i=1}^3 w_i^{D_{ij}},
 \qquad w_i\ge1.
\]
The column headed \(h\) imposes \(w_3\le h\) when a finite bound is specified. The sign column is the common sign of \(U,-V,Z,U-Z\).

To verify a sign, multiply by the listed sign and substitute these monomials. Divide out the highest power of each \(w_i\), leaving a polynomial in \(s_i=1/w_i\). In the C rows only, a further lower bound reduces the degrees. If any exponent of a monomial exceeds its corresponding limit in \((18,22,27)\), delete the monomial if its coefficient is positive. For a negative coefficient, replace each exponent by the smaller of itself and its limit. Both operations give lower bounds because \(0<s_i\le1\).

For a variable \(s_i\) of degree \(n_i\) with no upper bound on \(w_i\), substitute \(s_i=y_i/(1+y_i)\) and multiply by \((1+y_i)^{n_i}\). When \(w_i\le h\), substitute \(s_i=(1/h+y_i)/(1+y_i)\) and multiply by \(h^{n_i}(1+y_i)^{n_i}\). After these independent transformations all coefficients are nonnegative. The verifier also checks strict positivity of the corner coefficients obtained by taking degree \(n_i\) in each variable, with the additional choice of degree zero for a variable with a finite bound \(h\). This suffices for strict positivity throughout the region. An unbounded \(w_i\) is still finite at any point under consideration, so the corresponding \(s_i\) is strictly positive. A right endpoint \(s_i=1\) uses the coefficient of the highest power of \(y_i\).

### Exclusion of \(L\ge a\)

Write \(p=x/L\) and \(v=p/a\). We first record a bound used for both ranges of \(L\). If \(v\ge100\), then \(p<3(J+1)\). Indeed, otherwise \(x\ge p\ge3(J+1)\) gives
\[
 d/g<(1+1/a)(J+1)/x<0.335,\qquad Y/g<1/a,\qquad a/g<1/x\le 1/(100a).
\]
As \(d<(a+1)(J+1)\) and \(m<g\), the identity for \(eW\) gives the contradiction
\[
 p<\frac mW=\frac{d/a+m/(ag)}{1-(d+Y+a)/g}<2(J+1).
\]
By the height bound, for \(v\ge100\) we therefore have
\[
 \frac{v^2}{a}=\frac{p^2}{a^3}<9(5+a^{-3/2})^2<250. \tag{U3}
\]

Now suppose \(L\ge a\). Then \((a+x)/L>11\) implies \(p>10\). When \(v\ge100\), the stronger \(x\ge100a^2\) gives \(g>100a^3\). Since \(d<(a+1)(J+1)<5.1a^{5/2}\), we obtain \(d/g<0.003\) and \(1-(d+Y+a)/g>0.99\). The same expression for \(m/W\) gives \(p<5.2a^{3/2}\), so \(v^2/a<100/3\).

| Row | Base point | Rows of \(D\) | \(h\) | Sign |
|---|---|---|---:|:---:|
| A1 | 150,1500,150 | 011,111,121 | --- | \(-\) |
| A2 | 300,6000,300 | 011,121,010 | 15 | + |
| A3 | 300,90000,300 | 011,121,010 | 100 | \(-\) |
| A4 | 300,9000000,300 | 011,121,252 | --- | + |

In each row \(w_1=L/a\). The following choices verify coverage.

* For \(v\le1/15\), use A1 with \(w_2=1/(15v),\ w_3=p/10\).
* For \(1/15\le v\le1\), use A2 with \(w_2=a/300,\ w_3=15v\).
* For \(1\le v\le100\), use A3 with \(w_2=a/300,\ w_3=v\).
* For \(v\ge100\), use A4 with \(w_2=100a/(3v^2),\ w_3=v/100\). The stronger bound just proved ensures \(w_2\ge1\).

All four rows pass the sign test. Hence \(L<a\).

### Exclusion of \(x\ge a>L\)

Put \(\theta=x/a,\ z=a/L\). Then \(\theta\ge1,\ z>1,\ v=\theta/L\) and \(z(1+\theta)>11\). We first cover \(v\le100\).

| Row | Base point | Rows of \(D\) | \(h\) | Sign |
|---|---|---|---:|:---:|
| B1 | 25,125,25 | 111,110,121 | --- | + |
| B2 | 54,54,15 | 111,110,010 | 2 | + |
| B3 | 36,72,20 | 111,110,010 | 3 | \(-\) |
| B4 | 150,100,10 | 110,121,010 | 3 | \(-\) |
| B5 | 50,50,5 | 110,121,010 | 10 | \(-\) |
| B6 | 25,125,25 | 110,121,010 | 10 | \(-\) |
| B7 | 100,50,2 | 110,121,010 | 4 | \(-\) |
| B8 | 25,625,25 | 110,121,010 | 100 | + |
| B9 | 30,90,3 | 110,121,010 | 100 | \(-\) |
| B10 | 50,50,1 | 110,121,010 | 100 | \(-\) |
| B11 | 150,75,5 | 110,121,010 | 2 | \(-\) |

Subscripts 0 denote values at the base point. In B1,
\((v,z,\theta)=(v_0/w_1,z_0w_2,\theta_0w_3)\).
In B2 and B3,
\((L,z,\theta)=(L_0w_1,z_0w_2,\theta_0w_3)\).
In B4 through B11,
\((z,L,v)=(z_0w_1,L_0w_2,v_0w_3)\).
Each triple determines \(a,x,L\) uniquely.

* If \(v\le1/5\) and \(\theta\ge5\), take B1. If \(1\le\theta\le2\), then \(z>11/3>18/5\), so B2 applies when \(L\ge15\). If \(2\le\theta\le5\), then \(z>11/6>9/5\), so B3 applies when \(L\ge20\). The remaining points satisfy \(5\le L<20\) and \(v>1/15\), since either \(L<15,\ \theta\ge1\) or \(L<20,\ \theta\ge2\). For \(L\ge10\), use B4 since \(z>301/20>15\). For \(L<10\), use B11 since \(v>1/10,\ z>30\).
* If \(1/5\le v\le1\), use B6 for \(L\ge25\) and B5 for \(5\le L<25\), where \(z>10\). For \(2\le L\le4\) we have \(v\ge1/4,\ z>50\), giving B7. For \(L=1\) we have \(v=\theta\ge1\), giving B10. Here we use that \(L\) is an integer.
* If \(1\le v\le100\), take B8 for \(L\ge25\), B9 for \(3\le L<25\) and B10 for \(1\le L<3\). In the last two intervals \(a\ge301\) implies \(z>10\) and \(z>50\), respectively.

It remains to cover \(v\ge100\). The following three rows use (U3).

| Row | Base point | Rows of \(D\) | \(h\) | Sign |
|---|---|---|---:|:---:|
| C1 | 40,4000,1 | 110,230,011 | 8 | + |
| C2 | 9,8100,9 | 110,230,121 | --- | + |
| C3 | 40,160000,40 | 230,121,252 | --- | + |

* For \(1\le L\le8\), take C1 with \(w_1=250a/v^2,\ w_2=v/100,\ w_3=L\).
* For \(L\ge9,\ z\ge(v/100)^2\), take C2 with \(w_2=v/100,\ w_1=z/w_2^2,\ w_3=L/9\).
* For \(L\ge9,\ z\le(v/100)^2\), take C3 with \(w_1=\sqrt z,\ w_2=250a/v^2,\ w_3=v/(100\sqrt z)\).

All eleven B rows and all three C rows pass the sign test. Together with the four A rows, this excludes the whole range \(x\ge a\), proving the proposition.

**Verification.** The certificates for this order are checked by `u2_sieve.py`, `u2_cert.py`, `u2_j310.py`, `high_height.py`, `u2_eff.py`, `u2_middle.py` and `u2_outer.py`. The polynomial dictionaries have the corresponding file names with the extension `.json`. Neither the sieve nor the height calculation requires a dictionary. The shared modules are `u2_normfast.py` and `high_Lcheck.py`.

## Partition of the remaining order

We have reduced to \(a<d<g,\ x<a\). Put
\[
 z=a/L,\qquad y=a/x,\qquad T=xL/a,\qquad (a,x,L)=(zyT,zT,yT).
\]
We prove that \(T>2,\ y>\max(z,T)\). We may use \(y\ge1,\ x\ge12,\ a\ge301,\ z(1+1/y)>11\), so \(z>11/2\). The finite check gave \(\max(x,L)>200\). By the bounds on \(L\) and \(J\) in this order,
\[
 L>\frac{a^2}{d(1+1/x)},\qquad d=a+(a+1)J-W<(a+1)x .
\]
Therefore \(v=1/T=z/x<(1+1/x)(1+1/a)<1.1\). If \(L\ge x\), then \(a=zL>11x/2\) and \(z<x+1+(x+1)/a<x+5/4\). Put \(v'=v/(1+5/(4x))\). For \(L\ge x,\ T\le2\) we have \(0.45\le v'<1\).

The following coordinates determine monomial substitutions with the displayed weights. For Es and Fs the range is given in \(v'\), but the monomial formula uses \(v=(1+5/(4x))v'\).

| Type | Coordinates | Weights |
|---|---|---|
| G | \(L,x/L,v\) | 211,110,100 |
| Es | \(L/x,x^2/L,v'\) | 312,211,100 |
| F or Fs | \(L/x^2,x,v\) or \(L/x^2,x,v'\) | 101,312,100 |
| C | \(y,z/y,T/z\) | 322,221,111 |
| D | \(z,y/z,T/y\) | 322,212,111 |
| A | \(z/(yT),y,T\) | 110,211,221 |
| B | \(yT/z,z/T,z/y\) | 322,211,221 |

The last column in the next table gives the cap for all three coordinates, with 46 denoting the triple \((46,48,42)\). Decimal bounds denote exact rationals. All four signed polynomials of the common test are strictly positive after multiplication by the indicated sign, checked by `n3_final.py` using `n3_final.json`.

| Row | Type | First | Second | Third | Sign | Cap |
|---|---|---|---|---|---|---|
| `G1_0` | G | \(\ge 50\) | \(\ge 1\) | \([0.5, 1.1]\) | \(-\) | 28 |
| `G2_1` | G | \(\ge 10\) | \(\ge 4\) | \([0.5, 1.1]\) | \(+\) | 16 |
| `G3_0` | G | \([1, 10]\) | \(\ge 20\) | \([0.5, 1.1]\) | \(-\) | 28 |
| `E1` | Es | \(\ge 1\) | \(\ge 50\) | \([0.45, 1]\) | \(+\) | 16 |
| `E2` | Es | \(\ge 2\) | \(\ge 12\) | \([0.45, 1]\) | \(+\) | 16 |
| `E5_1` | Es | \(\ge 4\) | \(\ge 3\) | \([0.45, 1]\) | \(+\) | 16 |
| `E6_0` | Es | \(\ge 8\) | \(\ge 1\) | \([0.45, 1]\) | \(-\) | 16 |
| `F4_0` | Fs | \([1, 2]\) | \(\ge 12\) | \([0.45, 1]\) | \(+\) | 16 |
| `F5_0` | F | \([2, 4]\) | \(\ge 12\) | \([0.5, 1.11]\) | \(+\) | 16 |
| `F6_0` | F | \(\ge 4\) | \(\ge 12\) | \([0.5, 0.8]\) | \(-\) | 28 |
| `F7_0` | Fs | \(\ge 4\) | \(\ge 12\) | \([0.7, 1]\) | \(+\) | 28 |
| `C4_1` | C | \(\ge 3\) | \(\ge 1\) | \(\ge 1\) | \(-\) | 46 |
| `C5_0` | C | \([1, 3]\) | \(\ge 2.75\) | \(\ge 1\) | \(-\) | 46 |
| `D1` | D | \(\ge 5\) | \(\ge 1\) | \(\ge 1\) | \(-\) | 16 |
| `A6_1` | A | \(\ge 1\) | \(\ge 1\) | \(\ge 6\) | \(+\) | 28 |
| `A7_0` | A | \(\ge 1\) | \(\ge 6\) | \(\ge 1.8\) | \(-\) | 16 |
| `A8_0` | A | \(\ge 1\) | \([1, 6]\) | \([3, 6]\) | \(-\) | 28 |
| `A9_0` | A | \(\ge 1\) | \([1, 6]\) | \([1.8, 3]\) | \(+\) | 46 |
| `B2_0` | B | \(\ge 5\) | \(\ge 1\) | \(\ge 1\) | \(-\) | 16 |
| `B9_1` | B | \([3, 5]\) | \(\ge 1\) | \(\ge 1\) | \(+\) | 46 |
| `B15_1` | B | \([1, 3]\) | \(\ge 5\) | \(\ge 1\) | \(-\) | 28 |
| `B16_0` | B | \([1, 3]\) | \(\ge 2\) | \(\ge 2\) | \(-\) | 46 |
| `B11_0` | B | \([2, 3]\) | \(\ge 1\) | \(\ge 3\) | \(+\) | 28 |
| `B23_0` | B | \([1, 2]\) | \([1, 2]\) | \(\ge 5\) | \(+\) | 46 |

For Es and Fs the third reciprocal coordinate is initially \(X_3=l_3/v\), taking the tabulated lower bound \(l_3\) on \(v'\). This is at most 1. After taking the lower bound by the cap rule, replace \(X_3\) by \((l_3/v')/(1+5/(4x))\), where \(1/x=X_1X_2/(l_1l_2)\) for Es and \(1/x=X_2/l_2\) for Fs. Clear the positive denominator and apply the coefficient test, including all finite endpoints.

### Coverage of the 24 rows

**Small \(T\).** Suppose \(T\le2\). If \(L\le x\), then \(x>200\) and \(0.5\le v<1.1\). Use the three G rows according as \(L\ge50,\ 10\le L<50,\ 1\le L<10\). If \(x<L\le x^2\), let \(u=L/x,\ w=x^2/L\). Since \(u^2w=L>200\), the four ranges starting at \(u=1,2,4,8\) give \(w\ge50,12,3,1\), respectively. Use the Es rows. If \(L\ge x^2\), split \(L/x^2\) at 2 and 4. In the last interval use F6 for \(v\le0.8\) and F7 otherwise, since \(0.8/(1+5/48)>0.7\).

**Largest \(T\).** Suppose \(T\ge2,\ T\ge\max(y,z)\). For \(y\le z\) use C4 if \(y\ge3\) and C5 otherwise, since \(z/y>11/(1+y)\ge2.75\) in the latter case. For \(z\le y\) use D1.

**Largest \(z\).** Suppose \(T\ge2,\ z\ge\max(y,T)\), so \(L\le x,\ x>200\). If \(z\ge yT\), use A6 for \(T\ge6\), A7 for \(y\ge6\), then A8 or A9 according as \(T\ge3\) or \(T\le3\).

Otherwise take the three B coordinates \(p_1,s_1,h_1\), all at least 1. We have \(x=p_1^2s_1h_1^2>200\). Use B2 or B9 for \(p_1\ge3\). For \(p_1\le3\), use B15 if \(s_1\ge5\), and B16 if both \(s_1,h_1\ge2\). In what remains \(s_1<5\), so \(9\cdot5\cdot2^2<200\) implies \(h_1>2\), and therefore \(s_1<2\). For \(2\le p_1\le3\), \(9\cdot2\cdot3^2<200\) gives \(h_1>3\) and B11 applies. For \(1\le p_1\le2\), \(4\cdot2\cdot5^2=200\) gives \(h_1>5\) and B23 applies.

Thus only \(T>2,\ y>\max(z,T)\) remains. In particular \(z+1\ge z(1+1/y)>11\), so \(z>10\).

## The region where \(y\) is largest

**Proposition.** In the case \(a<d<g\), put \(z=a/L,\ y=a/x,\ T=xL/a\). There is no solution with
\[
 z\ge10,\qquad T\ge2,\qquad y\ge\max(z,T).
 \tag{Y1}
\]
This includes the intersection of (Y1) with the surface \(L=x^2\). In the application, \(z(1+1/y)>11\) and \(y\ge z\) give \(z>10\).

**Proof.** We apply the quadratic norm test to 38 integer polynomials in \(a,x,L,K,W,C_0,h_0,Q_0\). The coefficients and the ranges of the parameters are recorded in `b4_proof.json`. Here we describe how the ranges cover (Y1) and how to verify the sign conditions on each of them.

Each record gives a base point \((a_0,x_0,L_0)\), three weight vectors, three rational lower bounds \(\ell_i\) for the reciprocal parameters, three degree cutoffs, a sign and the coefficient dictionary of a polynomial \(F\). A vector \((i,j,k)\) assigned to the parameter \(q\) multiplies the current values of \(a,x,L\) by \(q^i,q^j,q^k\), respectively. The parameters vary independently over \(q_i\ge1,\ 1/q_i\ge\ell_i\). We abbreviate \((i,j,k)\) to \(ijk\).

The identities \(a=zyT,\ x=zT,\ L=yT\) give the following changes in the three ratios.
\[
\begin{array}{c|ccc}
\text{weight} &z/z_0&y/y_0&T/T_0\\ \hline
101&1&q&1\\
111&1&1&q\\
211&q&q&1\\
212&1&q&q\\
322&q&q&q\\
312&q&q^2&1\\
313&1&q^2&q
\end{array}
\]
Put \(Z=z/10\) throughout. For \(T\ge10\) take \(H=T/10\). Both are at least one. The records in group A give these closed intervals for \(y\).
\[
\begin{array}{c|c|c|c}
\text{records}&\text{weights}&\text{lower endpoint}&\text{upper endpoint}\\ \hline
\mathrm{A1}&211,212,322&10\max(Z,H)&10ZH\\
\mathrm{A2}\text{--}\mathrm{A4}&211,212,101&10ZH&100ZH\\
\mathrm{A5}&211,212,312&100ZH&100Z^2H\\
\mathrm{A6}&312,212,313&100Z^2H&100Z^2H^2\\
\mathrm{A7}\text{--}\mathrm{A13}&312,313,101&100Z^2H^2&10^6 Z^2H^2\\
\mathrm{A14}&101,312,313&10^6Z^2H^2&+\infty
\end{array}
\]
For example, in A1 we have \(Z=q_1q_3,\ H=q_2q_3,\ y=10ZH/q_3\), and \(q_3\) may vary from 1 to \(\min(Z,H)\). In A5 the third parameter ranges from 1 to \(Z\) and \(y=100ZHq_3\). In A6 it ranges from 1 to \(H\) and \(y=100Z^2Hq_3\). In A2 through A4 the successive endpoints of \(y/(ZH)\) are \(10,30,60,100\). In A7 through A13 the intervals for \(y/(Z^2H^2)\) are
\[
 [100,400],\quad [400,1200],\quad [1000,10000],\quad
 [10000,40000],\quad [40000,160000],\quad
 [160000,480000],\quad [480000,10^6].
\]

For \(2\le T\le10\), groups B, C and D handle \(T\in[2,4],[4,6],[6,10]\), respectively. In each group the first record uses \(211,312,111\) and gives \(10Z\le y\le10Z^2\). The middle records use \(312,101,111\) and cover \(10\le y/Z^2\le10^4\). Their intervals for \(y/Z^2\) have the following lower endpoints and ratios of upper to lower endpoint.
\[
\begin{array}{c|l|l}
 &\text{lower endpoints}&\text{ratios}\\ \hline
 \mathrm B&10,40,100,1000,2000,4000,8000&4,4,10,2,2,2,5/4\\
 \mathrm C&10,40,160,640,2560&4,4,4,4,4\\
 \mathrm D&10,40,160,640,2560,5120&4,4,4,4,2,2
\end{array}
\]
The last record in each group uses \(101,312,111\) and gives \(y\ge10^4 Z^2\). Since \(y\ge z\ge10\) already implies \(y\ge T\) in this range, the records cover (Y1).

We give the precise polynomial checks for reproducibility. Write \(s=At\), let \(s'<0\) be its conjugate, put \(G=a^q\) and take \(D=A^n G\) as in the common quadratic test. Write
\[
 DF=Ps+R,\qquad N=A^n(GF)(GF'),
\]
where the prime denotes evaluation at the conjugate. In every record the four polynomials
\[
 GR,\qquad -GBP,\qquad N,\qquad GR-N
\]
have the specified strict sign. Indeed, after multiplying by that sign and substituting the three weights, we divide by the highest power of each parameter and work in \(u_i=1/q_i\). We discard positive terms exceeding a cutoff. In negative terms we replace each exponent by the minimum of that exponent and its cutoff. This gives a lower bound since \(0<u_i\le1\). For each coordinate substitute
\[
 u_i=\frac{1+\ell_i v_i}{1+v_i},\qquad v_i\ge0.
\]
After clearing the positive denominators the verifier checks that every coefficient is nonnegative and the constant term is positive. For each subset of the coordinates having \(\ell_i>0\) it also checks positivity of the coefficient of highest degree in those coordinates and degree zero in all others, with degrees taken before substitution. These checks include all the finite endpoints.

Consequently \(P\) and \(R\) have opposite signs and \(G(Ps'+R)\) has the sign of \(GR\) and greater absolute value. This yields
\[
 0<F=\frac{N}{G(Ps'+R)}<1,
\]
a contradiction. \(\square\)

**Verification.** Run `python -B b4_check.py`. In addition to all four sign tests in each of the 38 charts, the program verifies coverage independently by exact Fourier--Motzkin elimination in logarithmic coordinates. It uses `b4_proof.json`, `b3_norm.py`, `b3_large_check.py`, `high_Lcheck.py`, `b2_cover.py` and `b2_verify.py`.

## Conclusion and verification

In the normalized diagram \(e>g\). The case \(g=1\) and the two orders with \(g<a\) have been excluded. If \(a<g\), then \(e>d\), and the only possible strict orders are \(a<g<d<e\) and \(a<d<g<e\). The first is impossible below, on and above the diagonal \(L=x^2\). In the second the preliminary estimates, the partition and (Y1) cover every case. All equalities between cell entries are forbidden by hypothesis. This proves the theorem. \(\square\)

**Certificate counts.** The following counts refer to the final partition checks. The preliminary identities, divisibility arguments, discriminant tests, and the earlier checks for the small and intermediate ratios are additional.

| Range | Dictionaries | Strict signs |
|---|---|---|
| \(g<e<a,\ e>3g\) | 79 | 316 |
| \(a<g<d,\ L<x^2\) | 14 | 80 |
| \(a<g<d,\ L>x^2,\ x\ge2\) | 109 | 436 |
| \(a<d<g,\ J\le10\) | 81 | 324 |
| \(a<d<g,\ L\ge a\) or \(x\ge a\) | 18 | 72 |
| Remaining partition and (Y1) | 62 | 248 |
| Total | 363 | 1476 |

In the second row three dictionaries are each used for three fixed values of \(L\), accounting for the extra 24 sign tests.

**Reproduction.** The supplementary directory `verification` contains all the coefficient files, source code and transcripts. Use Python 3.12, python-flint 0.9.0 and JDK 21 with the Java launcher on the path. Enable Python assertions and run the following command from that directory.

    python -B verify_all.py

The five groups are `pairs`, `bounds`, `lower`, `middle` and `upper`. To rerun one group, append its name to the command. The program stops on a failed check. Review the outputs against `log_pairs.txt`, `log_bounds.txt`, `log_lower.txt`, `log_middle.txt` and `log_upper.txt`. Where a finite loop is used, the surrounding argument derives a complete parameter range or separately excludes its complement. Verification does not require access to a search service, a numerical optimizer or a language model.

**Contributions.** BBmmo-code directed the research project, requested a complete proof and reproducibility checks, and approved public release. GPT, operating through OpenAI Codex with parallel AI assistants, developed the argument, searched for certificates, wrote the programs and manuscript, and performed internal checks. No claim of priority, independent human verification or external peer review is made.

**Availability.** The [versioned release](https://github.com/BBmmo-code/friedman-1018-eight/releases/tag/v1.0.0) includes the proof, certificate data, verification code and reference logs. The manuscript and original certificate data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The verification software is distributed under the [MIT License](LICENSE-code.txt).

**Sources.** Erich Friedman, [Math Magic, October 2018](https://erich-friedman.github.io/mathmagic/1018.html), eight-cell diagram under Unknown Cases, and [Unsolved Problems from Math Magic](https://erich-friedman.github.io/mathmagic/unsolved.html), item 30 at the time of consultation. For the separate seven-cell question see Yusuke Saito, [proof for the seven-cell sum-product polyomino](https://github.com/retortpasta/mathmagic-1018-7cell-sum-product-polyomino/blob/f1f159be994e8000edfa3a39068d15fee8ab820d/PROOF.md). Consulted 26 December 2026.
