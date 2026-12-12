"""Small deterministic checks of the fixed generators and a pending preparation frame."""
from itertools import product

if not __debug__:
    raise RuntimeError("Enable assertions")


def check_words(r, modulus):
    q = 1 << r
    def mul(x,y):
        z = 0
        while x:
            if x & 1:
                z ^= y
            x >>= 1
            y <<= 1
            if y >= q:
                y ^= modulus
        return z
    inv = {x:next(y for y in range(1,q) if mul(x,y)==1) for x in range(1,q)}
    def compose(left,right):
        a,b,c,d = left
        e,f,g,h = right
        return tuple(mul(u,v)^mul(w,z) for u,v,w,z in
                     ((a,e,b,g),(a,f,b,h),(c,e,d,g),(c,f,d,h)))
    I=(1,0,0,1)
    t=(2,0,0,inv[2])
    t_inv=(inv[2],0,0,2)
    U=(1,1,0,1)
    W=(0,1,1,0)
    forms={0:()}
    for i in range(r):
        step=1
        for j in range(2*i):
            step=mul(2,step)
        forms={z^(step if bit else 0):digits+(bit,) for z,digits in forms.items() for bit in (0,1)}
    assert len(forms)==q
    def upper(z):
        word=[]
        for i,bit in enumerate(forms[z]):
            if i: word.append(t)
            if bit: word.append(U)
        return word+[t_inv]*(r-1)
    def factor(g):
        a,b,c,d=g
        if c==0:
            return [W]+factor(compose(W,g))
        return upper(mul(a^1,inv[c]))+[W]+upper(c)+[W]+upper(mul(d^1,inv[c]))
    group=[(a,b,c,d) for a,b,c,d in product(range(q),repeat=4) if mul(a,d)^mul(b,c)==1]
    longest=0
    for g in group:
        result=I
        word=factor(g)
        for obj in word: result=compose(result,obj)
        assert result==g
        longest=max(longest,len(word))
    assert longest<=9*r+3 and len(group)==q**3-q
    for gen in (t,t_inv,U,W):
        index={g:i for i,g in enumerate(group)}
        image=[index[compose(gen,g)] for g in group]
        x=list(range(len(group)))
        y=list(range(len(group),2*len(group)))
        before_x,before_y=x[:],y[:]
        for i,j in enumerate(image): x[i],y[j]=y[j],x[i]
        x,y=y,x
        assert all(x[j]==before_x[i] and y[i]==before_y[j] for i,j in enumerate(image))
    print("q", q,"elements",len(group),"longest generator word",longest,"two-row swaps",len(group)*4)


def check_frame():
    # Steane logical zero. Add a dependent check to include illegal reports.
    rows=[sum(1 << j for j in range(7) if ((j+1)>>b)&1) for b in range(3)]
    rows.append(rows[0]^rows[1]^rows[2])
    def syn(z):
        return sum(((z & row).bit_count()&1)<<i for i,row in enumerate(rows))
    def small(z):
        return (1<<((z&7)-1)) if z&7 else 0
    def pending(y):
        # A deliberately high-weight section on the legal syndromes.
        return small(y)^127
    def uniform_zero(z):
        # Relative signs of the eight nonzero basis amplitudes of Z(z)|0_L>.
        return tuple((z & word).bit_count()&1 for word in all_words)
    all_words=[(rows[0]*i)^(rows[1]*j)^(rows[2]*k) for i,j,k in product(range(2),repeat=3)]
    count=illegal=0
    for raw in range(128):
        for flip in (0,1,2,4,8):
            y=syn(raw)^flip
            p=pending(y)
            residual=small(syn(raw)^syn(p))
            assert p.bit_count()>=6
            assert residual.bit_count()<=int(bool(flip))
            assert uniform_zero(raw)==uniform_zero(p^residual)
            # Compare to the immutable local record throughout the wait.
            physical=raw
            for disturbance in [0]+[1<<i for i in range(7)]:
                physical^=disturbance
                physical^=small(syn(physical)^y)
                assert uniform_zero(physical^p)==uniform_zero(0)
                count+=1
                illegal+=int(syn(p)!=y)
    print("Steane pending-frame checks", count,"including illegal reports",illegal)


check_words(2,0b111)
check_words(4,0b10011)
check_frame()
