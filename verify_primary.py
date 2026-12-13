"""Exact recursive dyadic cover, fixed-point support planes and Sturm."""
import gzip,json
from fractions import Fraction as F
from math import isqrt,comb
from pathlib import Path
base=Path(__file__).resolve().parent/'certificates'
S=1<<96
D=1<<40
ref=[184289714209,319199148322,-72869496005,126213669403,-268885961181,-465724146207]
def check(ok):
    if not ok: raise ValueError('rejected')
def plane(row,k,m,h,B):
    n=row[0]
    check(1<=n<=20 and len(row)==6*n+1)
    G=[0]*7
    mass=0
    for i in range(1,len(row),6):
        x,y,z,a,b,w=row[i:i+6]
        check(x>=0 and w>0 and a*a+b*b>0)
        den=isqrt((x*x+y*y+z*z)**5*(a*a+b*b))+1-a*x**5
        check(den>1<<200)
        mass+=w
        j=1
        for power in range(1,6):
            a,b=a*y-b*z,b*y+a*z
            if power<2:continue
            c=x**(5-power)
            # Upper denominator gives a weaker valid support plane.
            # Each fixed-point component error is less than 2 ulps
            # after rounding B if |component| <= den.
            check(max(abs(a),abs(b))*c<=16*den)
            f=B[power]*c
            if power==k:G[0]+=w*(a*f//den)
            else:
                G[j]+=w*(a*f//den)
                G[j+1]+=w*(-b*f//den)
                j+=2
    G[0]-=120*mass
    t=isqrt(D*D+sum(u*u+v*v for u,v in zip(m,h)))
    # 2t sqrt(1+|v|^2) <= t^2 + 1 + |v|^2
    W=S*mass
    L=2*t*G[0]*D-W*(D*D+t*t)
    for j,(u,r) in enumerate(zip(m,h),1):
        L+=2*t*G[j]*u-W*(u*u+r*r)-2*r*abs(t*G[j]-W*u)
    check(L>0)
def near(k,m,h):
    check(k in (3,4))
    check(sum((abs(10**12*u-D*(v if k==3 else 0))+10**12*r+2*D)**2 for u,r,v in zip(m,h,ref))<=(3000000*D)**2)
def cover(k,B):
    counts=[0]*5
    def rec(m,h,d):
        check(d<160)
        row=list(map(int,next(stream).split()))
        n=row[0]
        if n==0:
            check(len(row)==1)
            j=h.index(max(h))
            h=h.copy()
            check(h[j]%2==0)
            h[j]//=2
            for sign in (-1,1):
                a=m.copy()
                a[j]+=sign*h[j]
                rec(a,h,d+1)
            counts[0]+=1
        elif n==-1:
            check(len(row)==1 and any(sum(max(0,abs(m[l])-h[l])**2 for l in (j,j+1))>D*D for j in (0,2,4)))
            counts[1]+=1
        elif n==-2:
            check(len(row)==1)
            near(k,m,h)
            counts[2]+=1
        else:
            plane(row,k,m,h,B)
            counts[3]+=1
            counts[4]+=n
    with gzip.open(base/f'chart{k}.gz','rb') as stream:
        rec([D//2]*2+[0]*4,[D//2]*2+[D]*4,0)
        check(not stream.read(1))
    print('chart',k,'splits disk local linear witnesses',*counts,flush=True)
def trim(p):
    while p and p[-1]==0:p.pop()
    return p
def rem(p,q):
    p=p.copy()
    while len(p)>=len(q):
        a=F(p[-1],q[-1])
        for j,y in enumerate(reversed(q)):p[-1-j]-=a*y
        trim(p)
    return p
def sturm(p):
    seq=[p,[j*p[j] for j in range(1,len(p))]]
    while len(seq[-1])>1:seq.append([-a for a in rem(*seq[-2:])])
    def var(x):
        signs=[sum(c*x**j for j,c in enumerate(q)) for q in seq]
        signs=[z>0 for z in signs if z]
        return sum(x!=y for x,y in zip(signs,signs[1:]))
    return var(0)-var(1)
def irreducible(p):
    from itertools import product
    for n in range(1,len(p)//2+1):
        for q in product(range(3),repeat=n):
            check(any(a%3 for a in rem(p,list(q)+[1])))
class I:
    def __init__(self,a,b=None):
        self.l,self.r=F(a),F(a if b is None else b)
    def __add__(s,t):
        t=iv(t)
        return I(s.l+t.l,s.r+t.r)
    __radd__=__add__
    def __neg__(s):return I(-s.r,-s.l)
    def __sub__(s,t):return s+-iv(t)
    def __rsub__(s,t):return iv(t)+-s
    def __mul__(s,t):
        t=iv(t)
        v=[x*y for x in (s.l,s.r) for y in (t.l,t.r)]
        return I(min(v),max(v))
    __rmul__=__mul__
    def __pow__(s,k):
        if k<0:
            check(s.l*s.r>0)
            return I(1/s.r,1/s.l)**(-k)
        a=I(1)
        for i in range(k):a=a*s
        return a
    def __truediv__(s,t):return s*iv(t)**-1
    def __rtruediv__(s,t):return iv(t)*s**-1
    def root(s):
        d=10**100
        return I(F(isqrt(int(s.l*d*d)),d),F(isqrt(int(s.r*d*d))+1,d))
    def inside(s,l,r):check(F(l)<s.l<=s.r<F(r))
def iv(x):return x if isinstance(x,I) else I(x)
def algebra(c):
    check(c['binomial']==[comb(5,i) for i in range(6)] and c['radius']==3 and c['chart']==list(range(2,6)))
    p=c['quartic']
    check(p==[-1,-1,4,4,4] and sturm(p)==1)
    check(c['overlap']==[1024,-9141,27634,-32316,12824] and c['amplitude']==[25,0,-475,0,7630,0,-18980,0,12824])
    for q in (p,c['overlap'],c['amplitude']):irreducible(q)
    for i in range(17):
        # Clear denominators and check the derivative numerator and xi substitution.
        check((-5*i**5*(1-i*i)-(1-i**5)*(1-5*i*i))==(1-i)*sum(a*i**j for j,a in enumerate(p)))
        check(sum(a*(1-i*i)**j for j,a in enumerate(c['overlap']))==sum(a*i**j for j,a in enumerate(c['amplitude'])))
    vals=[]
    for i in range(41):
        n=5*i*i*(1-i*i)**4
        vals.append(sum(a*n**j*(n+(1-i**5)**2)**(4-j) for j,a in enumerate(c['overlap'])))
    r=[];prod=[F(1)]
    for i in range(41):
        r=[x+vals[0]*y for x,y in zip(r+[0],prod)]
        prod=[F(a-i*b,i+1) for a,b in zip([0]+prod,prod+[0])]
        vals=[b-a for a,b in zip(vals,vals[1:])]
    check(not rem(trim(r),p))
    lo,hi=F(0),F(1)
    for _ in range(330):
        v=(lo+hi)/2
        if sum(a*v**j for j,a in enumerate(p))>0:hi=v
        else:lo=v
    x=I(lo,hi);y=(1-x*x).root()
    b=(1-x**5)/(x*y**4)
    M=5/(5+b*b)
    for name,a in zip(('x','b','M','xi'),(x,b,M,(1-M).root())):
        d=F(c[name])
        a.inside(d,d+F(1,10**(len(c[name])-2)))
    (5*x*x*y**8-M).inside('0.1',1)
    z=x**5;h=1-z;K=b*b/5
    z.inside('.022','.023')
    K.inside('2.34','2.35')
    (2*K/h).inside('4.79','4.81')
    R=10*x*x*y*y+16*z*z
    (I('10.5')-(h/4+z*F(41,2)**2)/2).inside('5.7',6)
    (I('2.5')-(R-16*z)*F(9,16)).inside('1.73','1.74')
    for j,bound in [(2,'15.85'),(3,'4.41'),(5,'3.42')]:
        (1/(comb(5,j)*x**(10-2*j)*y**(2*j))).inside(1,bound)
    A=[]
    for j in range(6):
        a=comb(5,j)*x**(5-j)*(-y)**j+b*(comb(4,j)*x**(j+1)*y**(4-j)-(comb(4,j-1)*x**(j-1)*y**(6-j) if j else 0))
        A.append(a/I(comb(5,j)).root())
    (A[0]-1).inside('-1e-90','1e-90')
    A[1].inside('-1e-90','1e-90')
    A[3].inside('-1.28','-1.27')
    v=[]
    for j,sgn,sgn2 in [(2,-1,-1),(4,-1,1),(5,1,1)]:
        a=A[j]/(-2*A[3])
        v.extend([a*sgn,a*sgn2*I(3).root()])
    for a,d in zip(v,ref):(a*10**12-d).inside(-2,2)
    B={}
    for j in range(2,6):
        bnd=(K*comb(5,j)).root()*S
        check(int(bnd.l)==int(bnd.r))
        B[j]=int(bnd.l)
    return B
if __name__=='__main__':
    c=json.loads((base/'constants.json').read_text())
    B=algebra(c)
    for k in c['chart']:cover(k,B)

def margins():
    e=F(1,20000)
    check(F('1.54')*3<5 and (5+5*5*F('1.83'))*F('.55')<50)
    check(F('4.79')-F('2.5')/10000>F('4.78') and F('4.81')+F('2.5')/10000<F('4.82'))
    check(F('1.999')-F('4.82')*F('.023')>F(16,9))
    check(F(16)/F('4.78')<4 and 4+9*F('.023')<5)
    check(F('15.85')*16*e+F('3.42')*(16+64*e)<56)
    check(F('5.7')-F('15.85')/F('4.78')>2 and F('1.73')-F('7.83')/F('4.78')>F('.09'))
    fac=F(101,100)
    check(1/(1-29*e)<fac)
    costs=[(4*F('2.5')**2/2+2*fac)*e,F('.023')*29**3*fac/6,F('.023')*9*29*fac,128*fac,12,64*fac,64,fac*99*F('1.5')**3/6,F(56)/F('4.78')]
    check(sum(costs)<450 and F('.045')*(1-16*e**2-16*e-64*e**2)>450*e)
    check(F(6,2772)*sum(F(comb(5,i)**2,min(i,5-i)+1) for i in range(6))==F(281,1386))
    for j in range(6):
        t=F(j,5)
        a=[comb(5,i)*t**i*(1-t)**(5-i) for i in range(6)]
        check(1-sum(x*y for x,y in zip(a,[1,0,F(5,8),F(7,4),F(9,16),1]))==F(5,16)*t*(1-t)*(3*t-2)**2*(3*t+4))
    check([F(243,80)*comb(5,i)*2**i/243 for i in range(2,6)]==[F(1,2),1,1,F(2,5)])
def negative(c,B):
    import copy
    def reject(name,call):
        try:call()
        except ValueError:print('rejected',name)
        else:raise RuntimeError(name)
    for name in c:
        d=copy.deepcopy(c)
        if isinstance(d[name],list):d[name][0]+=1
        elif isinstance(d[name],str):d[name]='0.'+'9'*71
        else:d[name]+=1
        reject('changed '+name,lambda:algebra(d))
    reject('wrong local chart',lambda:near(2,[0]*6,[1]*6))
    reject('oversize local box',lambda:near(4,[0]*6,[D]*6))
    for name,row in [('negative weight',[1,1,1,1,1,1,-1]),('missing witness',[1]),('null phase',[1,D,D,D,0,0,D]),('false separation',[1,D,D,0,-D,0,D])]:
        reject(name,lambda:plane(row,2,[0]*6,[D]*6,B))
if __name__=='__main__':
    margins()
    negative(c,B)
    print('PASS primary',c['M'],c['xi'])
if __name__=='__main__':
    def logiv(z):
        u=(z-1)/(z+1)
        check(0<u<F(3,5))
        terms=sum(2*u**j/j for j in range(1,151,2))
        return I(terms,terms+2*u**151/(151*(1-u*u)))
    d=F(c['M'])
    ans=I(logiv(1/(d+F(1,10**71))).l,logiv(1/d).r)/logiv(F(2))
    ans.inside('1.74226894803458823626','1.74226894803458823627')
    print('logarithm enclosure passed')
if __name__=='__main__':
    # Polarization on the three real kernel coordinates, affine in z,R2.
    for z in (F(0),F(1)):
        for R2 in (F(0),F(1)):
            for a,p,q in [(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,0,1),(0,1,1)]:
                total=F(0)
                for A,P,Q0 in [(a,p,q),(-a,q,-p),(a,-p,-q),(-a,-q,p)]:
                    t=-F(3,2)*P
                    beta=F(A,2)+2*Q0
                    alpha=5*A
                    total+=(-(1-z)*beta**2+16*z*t*t-z*(4*alpha+beta)**2-R2*t*t)/2
                    total+=(2*alpha+beta)*A-2*t*P+2*beta*Q0
                check(total/4==(F(21,2)-(1+1680*z)/8)*a*a+(F(5,2)-F(9,16)*(R2-16*z))*(p*p+q*q))
    print('polarized contact identity passed')
