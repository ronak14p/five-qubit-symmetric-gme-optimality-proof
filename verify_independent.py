"""Separate replay using endpoint boxes, all vertices and integer radicals."""
from math import isqrt,comb
from fractions import Fraction as Q
import json,gzip
from pathlib import Path
folder=Path(__file__).resolve().with_name('certificates')
def require(x):
    if not x:raise ArithmeticError("invalid")
def value(p,x):
    ans=0
    for a in p[::-1]:ans=ans*x+a
    return ans
def irreducible(f):
    # Frobenius criterion for degrees 4 and 8
    n=len(f)-1
    require(n in (4,8) and f[-1]%3)
    def reduce(a,b):
        while len(a)>=len(b):
            t=a[-1]*b[-1]%3
            for j in range(1,len(b)+1):a[-j]=(a[-j]-t*b[-j])%3
            while a and a[-1]==0:a.pop()
        return a
    u=[0,1]
    for i in range(n):
        a=[0]*(len(u)*3-2)
        a[::3]=u
        u=reduce(a,f)
        if i==n//2-1:
            b=u[:]+[0,0]
            b[1]=(b[1]-1)%3
            while b and b[-1]==0:b.pop()
            a=[j%3 for j in f]
            while b:a,b=b,reduce(a,b)
            require(len(a)==1)
    require(u==[0,1])
def root(a):
    S=10**112
    return Q(isqrt(a.numerator*S*S//a.denominator),S)
def algebra(data):
    require(data['chart']==[2,3,4,5] and data['binomial']==[1,5,10,10,5,1] and data['radius']==3)
    f=data['quartic'];g=data['overlap'];l=data['amplitude']
    require(f==[-1,-1,4,4,4] and g==[1024,-9141,27634,-32316,12824] and l==[25,0,-475,0,7630,0,-18980,0,12824])
    for a in (f,g,l):irreducible(a)
    # direct polynomial division with dense convolution
    def mul(a,b):
        u=[0]*(len(a)+len(b)-1)
        for j,v in enumerate(a):
            for k,w in enumerate(b):u[j+k]+=v*w
        return u
    N=[0,0,5,0,-20,0,30,0,-20,0,5]
    D=N[:];D[0]+=1;D[5]-=2;D[10]+=1
    buf=[Q(0)]*41
    for i,w in enumerate(g):
        p=[w]
        for j in range(4):p=mul(p,N if j<i else D)
        buf=[a+b for a,b in zip(buf,p)]
    for i in range(40,3,-1):
        c=buf[i]/4
        for j in range(5):buf[i-4+j]-=c*f[j]
    require(not any(buf))
    require(all(value(g,1-i*i)==value(l,i) for i in range(9)))
    require(mul(f,[1,-1])==[-1,0,5,0,0,-4])
    # Exactly one sign change, with opposite endpoint signs.
    require(value(f,0)<0<value(f,1) and sum(a*b<0 for a,b in zip(f,f[1:]))==1)
    x=Q(data['x'])
    require(value(f,x)<0<value(f,x+Q(1,10**71)))
    for _ in range(3):
        x-=value(f,x)/value([-1,8,12,16],x)
        x=Q(int(x*10**110),10**110)
    e=Q(1,10**105)
    require(value(f,x-e)<0<value(f,x+e))
    y=root(1-x*x)
    b=(1-x**5)/(x*y**4)
    M=5/(5+b*b)
    # On .466 < x < .467 all substitutions below have error < 10^-90.
    for k,t in zip(['x','b','M','xi'],[x,b,M,root(1-M)]):
        d=Q(data[k])
        require(len(data[k])==73 and d+Q(1,10**90)<t<d+Q(1,10**71)-Q(1,10**90))
    require(5*x*x*y**8>M+Q(1,10))
    K=b*b/5;z=x**5
    require(23401<10000*K<23499 and 2201<100000*z<2299 and 47901<20000*K/(1-z)<48099)
    require(10500-125*(1-z+1681*z)>5701)
    require(2500-Q(9000,16)*(10*x*x*y*y+16*z*z-16*z)>1731)
    for i,m in [(2,15850),(3,4410),(5,3420)]:
        w=comb(5,i)*y**(2*i)*x**(10-2*i)
        require(w<1 and 10000<(10*m-1)*w)
    # Substitute the side contact directly by polynomial multiplication.
    A=[1];B=[x,-y]
    for _ in range(5):A=mul(A,[x,-y])
    for _ in range(4):B=mul(B,[y,x])
    d=[(a+b*c)/root(Q(m)) for a,c,m in zip(A,B,data['binomial'])]
    require(abs(d[0]-1)+abs(d[1])<Q(1,10**90) and d[3]<-1)
    v=[]
    for j,s,t in [(2,1,1),(4,1,-1),(5,-1,-1)]:
        v.extend([s*d[j]/(2*d[3]),t*root(Q(3))*d[j]/(2*d[3])])
    return K-Q(1,10**90),[int(a*10**18) for a in v]
U=2**32
L=10**25
def local(k,box,ref):
    require(k==3 or k==4)
    distance=0
    for (a,b),w in zip(box,ref):
        z=w*U if k==3 else 0
        distance+=(max(abs(a*10**18-z),abs(b*10**18-z))+2*U)**2
    require(distance<=(3*10**12*U)**2)
def separate(k,box,items,lo):
    n,*a=items
    require(0<n<=20 and len(a)==n*6)
    T=0
    G=[0]*7
    for i in range(n):
        x,y,z,c,s,w=a[6*i:6*i+6]
        require(x>=0 and w>0 and c*c+s*s>0)
        # Binomial expansion of (y+iz)^k
        u=(x*x+y*y+z*z)**5*(c*c+s*s)
        d=isqrt(u-1)+1-c*x**5 if u else 0
        require(d>0)
        T+=w
        pos=1
        for j in range(2,6):
            A=sum(comb(j,r)*(-1)**(r//2)*z**r*y**(j-r) for r in range(0,j+1,2))
            B=sum(comb(j,r)*(-1)**(r//2)*z**r*y**(j-r) for r in range(1,j+1,2))
            p=lo*comb(5,j)*x**(2*(5-j))*L*L
            def scaled(t):
                v=isqrt(t*t*p//(d*d*10**88))
                return w*(v if t>=0 else -v)
            if j==k:G[0]+=scaled(c*A-s*B)
            else:
                G[pos]+=scaled(c*A-s*B)
                G[pos+1]+=scaled(-s*A-c*B)
                pos+=2
    vertices=[((G[0]-7*T)*U,U*U)]
    for (a,b),r in zip(box,G[1:]):
        vertices=[(v+r*t,d+t*t) for v,d in vertices for t in (a,b)]
    W=(L*T)**2
    require(all(v>0 and v*v>W*d for v,d in vertices))
def replay(k,K,ref):
    lo=int(K*10**88)
    todo=[[(0,U)]*2+[(-U,U)]*4]
    nodes=tests=spots=disc=0
    with gzip.open(folder/('chart%d.gz'%k)) as f:
        for line in f:
            require(todo)
            box=todo.pop()
            items=[int(i) for i in line.split()]
            nodes+=1
            if items==[0]:
                spans=[b-a for a,b in box]
                j=spans.index(max(spans))
                a,b=box[j]
                require(b-a>=2)
                t=(a+b)//2
                for pair in [(t,b),(a,t)]:todo.append(box[:j]+[pair]+box[j+1:])
            elif items==[-2]:
                local(k,box,ref)
                spots+=1
            elif items==[-1]:
                low=[0 if a<=0<=b else min(a*a,b*b) for a,b in box]
                require(max(low[i]+low[i+1] for i in range(0,6,2))>U*U)
                disc+=1
            else:
                separate(k,box,items,lo)
                tests+=items[0]
    require(not todo)
    print('chart',k,'nodes, witnesses, local, disk',nodes,tests,spots,disc,flush=True)
if __name__=='__main__':
    data=json.loads((folder/'constants.json').read_text())
    K,ref=algebra(data)
    for k in (2,4,5,3):replay(k,K,ref)

def estimates():
    q=Q(1,20000)
    require(23500<154**2 and 3*154<500 and 55*(500+25*183)<500000)
    require(47900-3>47800 and 48100+3<48200 and (1999*100-482*23)*9>1600000)
    require(1600<4*478 and 2*1600<8*478)
    require(1585*16*q+342*(16+64*q)<5600)
    require(370*478>158500 and 164*478>78300)
    # Monotone majorants for the absolute Taylor tails.
    require(101*(1-29*q)>100)
    require(23*29**3*101<95*600000 and 23*9*29*101<7*100000)
    require(128*101<13000 and 64*101<6500 and 101*99*27<57*4800)
    require(1+95+7+130+12+65+64+57+12<450)
    require(9*(1-16*q-80*q*q)>90000*q)
    require(Q(2+25,462)+Q(200,1386)==Q(281,1386))
    # Bernstein polynomial slack converted to monomial coefficients.
    a=[1,0,Q(5,8),Q(7,4),Q(9,16),1]
    b=[sum((1-a[i])*comb(5,i)*comb(5-i,j-i)*(-1)**(j-i) for i in range(j+1)) for j in range(6)]
    require(b==[0,5,Q(-65,4),Q(45,4),Q(135,16),Q(-135,16)])
    require([comb(5,i)*2**i for i in range(2,6)]==[40,80,80,32])
def invalid(data,ref):
    def fail(label,f):
        try:f()
        except ArithmeticError:print('rejected',label)
        else:raise AssertionError(label)
    for key,val in data.items():
        d=dict(data)
        d[key]=val[::-1] if type(val)==list else ('0.'+'0'*71 if type(val)==str else 0)
        if key=='binomial':d[key]=[1,5,9,9,5,1]
        fail('altered '+key,lambda:algebra(d))
    box=[(-U,U)]*6
    fail('near on chart 5',lambda:local(5,box,ref))
    fail('far from side',lambda:local(3,[(0,1)]*6,ref))
    for label,items in [('unweighted',[1,0,2,2,0,2,0]),('short row',[2,1,2,3]),('pole',[1,1,0,0,1,0,1]),('invalid cut',[1,1,0,0,-1,0,1])]:
        fail(label,lambda:separate(4,box,items,10**88))
if __name__=='__main__':
    estimates()
    invalid(data,ref)
    print('PASS independent',data['M'],data['xi'])
if __name__=='__main__':
    # -log2(M)=2-log(4M)/log(2). Use the alternating log(1+x) series.
    def ln(t,n):
        return sum((-1)**(j+1)*t**j/j for j in range(1,n+1))
    u=4*Q(data['M'])-1
    a=Q(1,2)
    b=Q(1,3)
    require(2-ln(u+Q(1,10**68),51)/(ln(a,100)+ln(b,100))>Q('1.74226894803458823626'))
    require(2-ln(u,50)/(ln(a,101)+ln(b,101))<Q('1.74226894803458823627'))
    print('logarithm enclosure passed')
if __name__=='__main__':
    from itertools import product
    # Twice the first imaginary displacement and twice the radial displacement
    # clear the denominators. Check every coefficient by interpolation.
    for a,p,q in product(range(3),repeat=3):
        for z,r in [(0,0),(1,0),(0,1)]:
            v=0
            for j in range(4):
                # Eight times the real quadratic using the expansion of each monomial.
                b=a+4*q
                t=-3*p
                v+=-(1-z)*b*b+z*(16*t*t-(40*a+b)**2)-r*t*t
                v+=4*(a*(20*a+b)-2*p*t+2*q*b)
                a,p,q=-a,q,-p
            require(v==4*(83-1680*z)*a*a+(80-18*(r-16*z))*(p*p+q*q))
    print('interpolated quadratic contact identity passed')
