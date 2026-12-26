import java.math.BigInteger;
import java.util.Arrays;
import static java.math.BigInteger.*;

public final class GridBound {
    static int limit;
    static long greater, quadratics, smaller, triples, ratios;
    static int[][] div;
    static int[] primes, factors = new int[8192];
    static BigInteger n(long x) { return valueOf(x); }
    static int gcd(int a, int b) {
        while (b!=0) { int t=a%b; a=b; b=t; }
        return a;
    }
    static void sieve(int bound) {
        int[] counts=new int[bound+1];
        for (int i=1;i<=bound;i++) for (int j=i;j<=bound;j+=i) counts[j]++;
        div=new int[bound+1][];
        for (int i=1;i<=bound;i++) div[i]=new int[counts[i]];
        Arrays.fill(counts,0);
        for (int i=1;i<=bound;i++) for (int j=i;j<=bound;j+=i) div[j][counts[j]++]=i;
        primes=new int[bound];
        int count=0;
        for (int i=2;i<=bound;i++) if(counts[i]==2) primes[count++]=i;
        primes=Arrays.copyOf(primes,count);
    }
    static void verify(BigInteger S,BigInteger a,BigInteger d,BigInteger e,BigInteger g) {
        BigInteger b=S.subtract(a),c=S.subtract(d),f=S.subtract(e),h=S.subtract(g);
        BigInteger[] x={a,b,c,d,e,f,g,h};
        if (a.compareTo(d)>=0 || a.compareTo(c)>=0 || e.compareTo(g)<=0) return;
        for (int i=0;i<8;i++) {
            if (x[i].signum()<=0) return;
            for(int j=0;j<i;j++) if(x[i].equals(x[j])) return;
        }
        BigInteger p=f.multiply(h);
        if (a.multiply(c).multiply(e).equals(p) && b.multiply(d).multiply(g).equals(p))
            throw new AssertionError("SOLUTION "+Arrays.toString(x));
    }
    static final boolean[] mod=new boolean[64*63*65];
    static {
        for(long j=0;j<mod.length;j++) mod[(int)(j*j%mod.length)]=true;
    }
    // g > a.  L0 = g-a-(a+1)x satisfies 0 <= L0 < a+x.
    static void largerG() {
        long m=mod.length;
        for (long a=1;2*a+1<=limit;a++) for (long x=1;a+(a+1)*x<=limit;x++) {
            long start=a+(a+1)*x;
            for (long g=start;g<=limit && g<start+a+x;g++) {
                greater++;
                long p=g-a, L=(g-1)*p+x, M=g*p*(p-x)-x*a*L;
                if(M<=0) throw new AssertionError();
                long B=x*a*a*L+x*x*a*g*g-x*M;
                long C0=(((x*x%m)*a%m)*g%m)*g%m*(a+x)%m;
                if (!mod[(int)(((B%m)*(B%m)+4*(M%m)*C0)%m)]) continue;
                quadratics++;
                BigInteger C=n(x*x*a).multiply(n(g*g*(a+x)));
                BigInteger D=n(B).pow(2).add(n(4*M).multiply(C));
                BigInteger r=D.sqrt();
                if(!r.pow(2).equals(D))continue;
                BigInteger[] t=n(B).add(r).divideAndRemainder(n(2*M));
                if(t[1].signum()!=0)continue;
                BigInteger[] h=t[0].multiply(n(p)).divideAndRemainder(n(x));
                BigInteger[] d=t[0].multiply(n(p-x)).divideAndRemainder(n(g*x));
                if(h[1].signum()!=0 || d[1].signum()!=0)continue;
                verify(h[0].add(n(g)),n(a),d[0],t[0].add(n(a+x)),n(g));
            }
        }
    }
    static void checkRatio(long e,long g,long w) {
        if((e%w)*(g%w)%w*((e-g)%w)%w!=0) return;
        triples++;
        BigInteger E=n(e),G=n(g),W=n(w),delta=n(e-g);
        BigInteger S=E.multiply(G).multiply(delta).divide(W);
        if(S.compareTo(E.add(G))<=0)return;
        BigInteger P=S.subtract(E).multiply(S.subtract(G));
        BigInteger[] ac=P.divideAndRemainder(E);
        if(ac[1].signum()!=0)return;
        BigInteger[] k=ac[0].multiply(delta).divideAndRemainder(S.multiply(G));
        if(k[1].signum()!=0)return;
        ratios++;
        BigInteger sum=S.subtract(k[0]);
        BigInteger disc=sum.pow(2).subtract(ac[0].shiftLeft(2));
        if(disc.signum()<=0)return;
        BigInteger r=disc.sqrt();
        if(!r.pow(2).equals(disc))return;
        BigInteger a=sum.subtract(r).shiftRight(1);
        if(a.compareTo(E)>0)verify(S,a,a.add(k[0]),E,G);
    }
    // g < e < a.  Factor g^2+w on the interval of possible w.
    static void smallerG() {
        int[] rest=new int[limit+35];
        int[] head=new int[limit+35];
        int[][] power=new int[limit+35][10], base=new int[limit+35][10];
        for (int g=2;g<=limit;g++) {
            int cap=g==2?26:(g*g-1)/(g-2);
            Arrays.fill(head,0,cap+1,0);
            for (int w=1;w<=cap;w++) rest[w]=g*g+w;
            for(int p:primes) {
                if(p*p>g*g+cap)break;
                for(int w=p-(g*g%p);w<=cap;w+=p) {
                    int r=1;
                    do { rest[w]/=p; r*=p; } while(rest[w]%p==0);
                    base[w][head[w]]=p;power[w][head[w]++]=r;
                }
            }
            for(int w=1;w<=cap;w++){
                smaller++;
                int z=rest[w], count=head[w];
                if(z>1){base[w][count]=z;power[w][count++]=z;}
                int len=1;factors[0]=1;
                for(int t=0;t<count;t++){
                    int used=len;
                    for(int r=power[w][t];r>1;r/=base[w][t]) for(int i=0;i<used;i++) factors[len++]=factors[i]*r;
                }
                int step=g/gcd(g,w);
                for(int u:div[w])for(int j=0;j<len;j++) {
                    long e=(long)u*factors[j];
                    if(e<=g || ((e%step)*(e%step)-w)%step!=0)continue;
                    if(gcd(factors[j],w/u)!=1) continue;
                    checkRatio(e,g,w);
                }
            }
        }
    }
    public static void main(String[] args){
        limit=Integer.parseInt(args[0]);
        if(limit<2||limit>12000)throw new IllegalArgumentException();
        sieve(limit+35);
        largerG();
        System.out.println("g>a tested "+greater+" quadratics past modular screen "+quadratics);
        smallerG();
        System.out.println("g<e<a tested "+smaller+" triples "+triples+" ratios "+ratios);
        System.out.println("no solution in either strict branch through g="+limit);
    }
}
