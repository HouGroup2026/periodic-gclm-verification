#!/usr/bin/env python3
"""Small scalar certificate for an explicit, nonstationary critical reference.

The reference is f0=(1+3*t+16*q*t^2)/(1+t)^7, t=x^2/4.
The output proves a coercivity bound for the derivative of the
parameter-adjusted critical PDE at this reference, and bounds its PDE
residual. It does NOT certify an exact profile or nonlinear existence.
All integrals are enclosed on the complete compact angle interval.
"""
from __future__ import annotations

import argparse
import bisect
import hashlib
import json
import math
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
from fractions import Fraction as F
from pathlib import Path

from interval import IV, PI, rational_bounds


# Polynomial lists use ascending powers. Their algebra is exact over F;
# interval evaluation is introduced only when enclosing a whole domain.
def trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def add(*polys):
    out = [F(0)] * max(map(len, polys))
    for p in polys:
        for i, v in enumerate(p):
            out[i] += v
    return trim(out)


def mul(p, q):
    out = [F(0)] * (len(p) + len(q) - 1)
    for i, v in enumerate(p):
        for j, w in enumerate(q):
            out[i+j] += v*w
    return trim(out)


def scale(p, c):
    return trim([c*v for v in p])


def power(p, n):
    out = [F(1)]
    for _ in range(n):
        out = mul(out, p)
    return out


def deriv(p):
    return [F(i)*p[i] for i in range(1, len(p))] or [F(0)]


def at(p, x):
    out = IV.exact(0)
    for c in reversed(p):
        out = out*x+c
    return out


def iv_horner(p,x):
    value=IV.exact(0)
    for c in reversed(p):
        value=value*x+c
    return value


def compact_coefficients(p,degree=32):
    # On |xi|<=1 the omitted coefficient absolute sum bounds the tail.
    tail=0.
    for c in p[degree+1:]:
        tail=math.nextafter(tail+c.absmax(),math.inf)
    return p[:degree+1],IV(-tail,tail)


def compact_horner(p,x):
    coefficients,tail=p
    return iv_horner(coefficients,x)+tail


class ChartPolynomial:
    """Outward Taylor charts for a high-degree exact rational polynomial.

    Chart centers and radii are positive dyadic rationals. Thus the affine
    coefficient transformation is monotone in every input coefficient;
    separate directed Decimal recurrences enclose all transformed
    coefficients without the cancellation of monomial interval Horner.
    """
    def __init__(self,p,nodes,precision=180):
        self.nodes=nodes
        self.fnodes=list(map(float,nodes))
        self.charts=[]
        for left,right in zip(nodes,nodes[1:]):
            center=(left+right)/2
            radius=(right-left)/2
            bounds=[]
            for rounding in [ROUND_FLOOR,ROUND_CEILING]:
                with localcontext() as ctx:
                    ctx.prec=precision
                    ctx.rounding=rounding
                    # These dyadics terminate with fewer than 50 digits.
                    c=Decimal(center.numerator)/Decimal(center.denominator)
                    r=Decimal(radius.numerator)/Decimal(radius.denominator)
                    pc=[Decimal(v.numerator)/Decimal(v.denominator) for v in p]
                    transformed=[pc[-1]]
                    for v in reversed(pc[:-1]):
                        transformed=[c*transformed[0]+v]+[
                            c*transformed[j]+r*transformed[j-1]
                            for j in range(1,len(transformed))]+[r*transformed[-1]]
                    bounds.append(transformed)
            coefficients=[IV(rational_bounds(F(lo))[0],rational_bounds(F(hi))[1])
                          for lo,hi in zip(*bounds)]
            # Derivatives here are with respect to xi=(u-center)/radius.
            # Each truncated derivative receives its own uniform tail bound.
            first=[j*coefficients[j] for j in range(1,len(coefficients))]
            second=[j*(j-1)*coefficients[j] for j in range(2,len(coefficients))]
            self.charts.append((center,radius,compact_coefficients(coefficients),
                                compact_coefficients(first),compact_coefficients(second)))

    def __call__(self,interval):
        first=max(0,min(len(self.charts)-1,bisect.bisect_right(self.fnodes,interval.lo)-1))
        last=max(0,min(len(self.charts)-1,bisect.bisect_left(self.fnodes,interval.hi)))
        results=[]
        for index in range(first,last+1):
            left=max(interval.lo,self.fnodes[index])
            right=min(interval.hi,self.fnodes[index+1])
            if left>right:
                continue
            center,radius,p,p1,p2=self.charts[index]
            domain=((IV(left,right)-center)/radius).intersect(IV(-1.,1.))
            midpoint=F.from_float((left+right)/2)
            middle=((IV.exact(midpoint)-center)/radius).intersect(IV(-1.,1.))
            delta=(IV(left,right)-midpoint)/radius
            # Taylor's formula encloses every point of this subinterval:
            # the midpoint evaluations are accompanied by a full-domain
            # second-derivative remainder, not treated as sampled bounds.
            value=compact_horner(p,middle)
            if p1[0]:
                value+=compact_horner(p1,middle)*delta
            if p2[0]:
                value+=compact_horner(p2,domain)*delta**2/2
            results.append(value)
        return IV.hull(*results)


def chart_nodes(count):
    # Floating sines only propose an exact rational partition; no claimed
    # trigonometric enclosure is used at this design step.
    den=2**44
    nodes=[F(0)]+[F(round(math.sin(math.pi*j/(2*count))**2*den),den)
                   for j in range(1,count)]+[F(1)]
    if any(a>=b for a,b in zip(nodes,nodes[1:])):
        raise ArithmeticError('Chart partition is not strictly increasing')
    return nodes


def rational_at(p, x):
    out = F(0)
    for c in reversed(p):
        out = out*x+c
    return out


def bernstein_coefficients(p):
    n = len(p)-1
    return [sum((p[k]*F(math.comb(i,k),math.comb(n,k))
                 for k in range(i+1)), F(0)) for i in range(n+1)]


def positive_bernstein(p,max_degree=256):
    # On [0,1] the Bernstein basis is a nonnegative partition of unity,
    # so nonnegative coefficients certify a global polynomial inequality.
    # Degree elevation preserves the represented polynomial exactly.
    n=len(p)-1
    values=bernstein_coefficients(p)
    while min(values)<0 and n<max_degree:
        values=[values[0]]+[
            F(i,n+1)*values[i-1]+F(n+1-i,n+1)*values[i]
            for i in range(1,n+1)]+[values[-1]]
        n+=1
    if min(values)<0:
        raise ArithmeticError(('Polynomial positivity unresolved',n,float(min(values))))
    return dict(degree=n,minimum=str(min(values)),coefficients=[str(v) for v in values])


def beta_integral(p,cos4=True,cos_power=2):
    # The answer is the exact coefficient of pi.
    # cos4: integral 4*cos(theta)^4*p(sin(theta)^2) dtheta.
    # Otherwise: integral p(sin(theta)^2) dtheta.
    out=F(0)
    for k,c in enumerate(p):
        moment=(F(2*math.comb(2*k,k)*math.comb(2*cos_power,cos_power),
                  4**(k+cos_power)*math.comb(k+cos_power,k))
                if cos4 else F(math.comb(2*k,k),2*4**k))
        out+=c*moment
    return out


def reciprocal_polynomial(p,center,order):
    # Write 1/p=(1/center)*sum_j (1-p/center)^j. The Bernstein
    # bounds certify both p>0 and a uniform geometric-series remainder.
    q=add([F(1)],scale(p,-1/center))
    n=len(p)-1
    values=bernstein_coefficients(p)
    lower=min(values)
    qb=max(abs(1-v/center) for v in values)
    while (qb>F(1,2) or lower<=0) and n<256:
        values=[values[0]]+[
            F(i,n+1)*values[i-1]+F(n+1-i,n+1)*values[i]
            for i in range(1,n+1)]+[values[-1]]
        n+=1
        lower=min(values)
        qb=max(abs(1-v/center) for v in values)
    if qb>=1 or lower<=0:
        raise ArithmeticError('Geometric reciprocal expansion lacks a uniform bound')
    term=[F(1)]
    total=[F(1)]
    for _ in range(order):
        term=mul(term,q)
        total=add(total,term)
    return scale(total,1/center),qb**(order+1)/lower,dict(
        center=str(center),order=order,ratio_upper=str(qb),
        denominator_Bernstein_degree=n,
        denominator_lower=str(lower),absolute_error_upper=str(qb**(order+1)/lower))


def sqrt_iv(v):
    if v.lo < 0:
        raise ArithmeticError('Square root of a negative interval')
    with localcontext() as ctx:
        ctx.prec = 45
        left = Decimal.from_float(v.lo).sqrt()
        right = Decimal.from_float(v.hi).sqrt()
        lo = F(left.next_minus()) if v.lo else F(0)
        hi = F(right.next_plus())
    return IV(rational_bounds(lo)[0], rational_bounds(hi)[1])


def sine_iv(theta):
    # theta is in [0,pi/2]; successive alternating terms decrease.
    out = IV.exact(0)
    for k in range(18):
        out += (-1)**k*theta**(2*k+1)/math.factorial(2*k+1)
    rem = (theta**37/math.factorial(37)).hi
    return IV(max(0.0, (out-IV.exact(rem)).lo),
              min(1.0, (out+IV.exact(rem)).hi))


def inverse_rational(matrix):
    n = len(matrix)
    aug = [[F(v) for v in row]+[F(i==j) for j in range(n)]
           for i,row in enumerate(matrix)]
    for j in range(n):
        pivot = next(i for i in range(j,n) if aug[i][j])
        aug[j],aug[pivot] = aug[pivot],aug[j]
        value = aug[j][j]
        aug[j] = [x/value for x in aug[j]]
        for i in range(n):
            if i != j:
                value = aug[i][j]
                aug[i] = [x-value*y for x,y in zip(aug[i],aug[j])]
    return [row[n:] for row in aug]


def interval_ldl(matrix):
    # Nonzero pivot intervals certify inertia by congruence, without
    # approximating eigenvalues. An unresolved sign stops the verification.
    n = len(matrix)
    lower = [[IV.exact(i==j) for j in range(n)] for i in range(n)]
    pivots = []
    for j in range(n):
        value = matrix[j][j]
        for k in range(j):
            value -= lower[j][k]**2*pivots[k]
        if value.lo <= 0 <= value.hi:
            raise ArithmeticError(('Unresolved LDL pivot',j,value.to_json()))
        pivots.append(value)
        for i in range(j+1,n):
            value = matrix[i][j]
            for k in range(j):
                value -= lower[i][k]*lower[j][k]*pivots[k]
            lower[i][j] = value/pivots[j]
    return pivots


def rational_basis(max_p):
    # H[(1+x^2/s^2)^(-p)]=(x/s) Q_p(t)/(1+t)^p,
    # P_p=s S_p(t)/(1+t)^(p-1), t=x^2/s^2.
    q = [F(1)]
    b = F(1)
    output = {}
    for p in range(1,max_p+1):
        if p >= 2:
            num = [b*math.comb(p,k)-(q[k-1] if k else 0)
                   for k in range(p)]
            s = []
            for k in range(p-1):
                s.append((num[k]-(2*k+1-2*p)*(s[k-1] if k else 0))
                         /(2*k+1))
            # Check the final coefficient of (S+2tS')/(1+t)^(p-1).
            assert -s[-1] == num[-1]
            output[p] = (b,s)
        qnew = [F(0)]*(p+1)
        for k,c in enumerate(q):
            qnew[k] += (1+F(1,2*p)+F(k,p))*c
            qnew[k+1] += (F(1,2*p)+F(k,p))*c
        q,b = qnew,b*F(2*p-1,2*p)
    return output


def reference(q):
    return reference_Q([16*q-2],q=q)


def reference_Q(q_coefficients,q=None,tail_order=5,spatial_scale=F(2)):
    # Q has ascending powers of z=(1+x^2/spatial_scale^2)^(-1).
    # In the integration coordinate u=1-z, f=(1-u)^k A(u), k=tail_order.
    if tail_order<5:
        raise ValueError('The energy construction requires tail_order>=5')
    spatial_scale=F(spatial_scale)
    s2=spatial_scale**2
    q_coefficients=list(map(F,q_coefficients))
    fp=add([F(tail_order+1)-s2,s2-tail_order],
           mul([F(1),F(-2),F(1)],q_coefficients))
    coeff={tail_order+i:c for i,c in enumerate(fp) if c}
    basis = rational_basis(max(coeff))
    b = sum((spatial_scale*c*basis[p][0] for p,c in coeff.items()),F(0))
    c = sum((F(2*p-1)/s2*spatial_scale*cp*basis[p][0]
             for p,cp in coeff.items()),F(0))
    a = 3*c/(6*b+c)
    gamma = (1-a)*b
    alpha = (3-a)/6
    # The local polynomial names z and om represent u and 1-u here;
    # the input Q still uses the reference coordinate z=1-u above.
    z,om = [F(0),F(1)],[F(1),F(-1)]
    aa=[F(1),F(tail_order)-s2]
    for i,cq in enumerate(q_coefficients):
        aa=add(aa,scale(mul(power(z,2),power(om,i)),cq))
    pp = [F(0)]
    for p,cp in coeff.items():
        for k,sk in enumerate(basis[p][1]):
            pp = add(pp,scale(mul(power(z,k),power(om,p-1-k)),spatial_scale*cp*sk))
    assert rational_at(pp,F(0)) == b
    assert rational_at(pp,F(1)) == 0
    dp = scale(mul(mul(z,om),deriv(pp)),2)
    jbar = scale(add(scale(aa,tail_order),scale(mul(om,deriv(aa)),-1)),2)
    jnum = mul(z,jbar)
    rr = add(mul(aa,add(scale(pp,1-a),dp,[-gamma])),scale(mul(pp,jnum),a))
    # Exact vanishing coefficients remove the origin factors before any
    # interval evaluation, avoiding a numerical division by u at u=0.
    assert rr[0] == rr[1] == 0
    rbar = rr[2:]
    damping = add(scale(aa,gamma),scale(mul(pp,aa),(5*a-2)/2),
                  scale(mul(dp,aa),-(2+a)/2),scale(mul(pp,jnum),-a/2))
    g = scale(pp,1/b)
    ee = add(scale(mul(aa,add([F(1)],scale(g,-1))),1-a/3),
             scale(mul(add([F(1)],scale(g,-(1-a/3))),jnum),-1))
    assert ee[0] == ee[1] == 0
    ebar = ee[1:]
    zz = [mul(om,aa),scale(mul(power(om,2),jbar),1/s2),
          scale(mul(z,aa),s2),scale(mul(power(om,2),ebar),1/s2)]
    # P(u)=(1-u)V(u): remove the tail factor by exact polynomial division.
    # Positivity of V is checked by the selected verification method.
    vv = [pp[0]]
    for k in range(1,len(pp)-1):
        vv.append(pp[k]+vv[-1])
    assert pp[-1] == -vv[-1]
    return dict(q=q,q_coefficients=q_coefficients,tail_order=tail_order,spatial_scale=spatial_scale,a=a,b=b,c=c,gamma=gamma,alpha=alpha,A=aa,P=pp,
                V=vv,jnum=jnum,Dnum=damping,rbar=rbar,Z=zz)


def reference_metadata(data):
    return dict(q=str(data['q']) if data['q'] is not None else None,
        k=data['tail_order'],
        scale=str(data['spatial_scale']),
        q_coefficients=[str(v) for v in data['q_coefficients']],
        reference=('(1+3*x^2/4+q*x^4)/(1+x^2/4)^7' if data['q'] is not None
                   else 'z^k*(1+(k-scale^2)*(1-z)+(1-z)^2*Q(z)), z=(1+x^2/scale^2)^(-1)'))


def certify(data,panels,rank_bound):
    tail_order=data['tail_order']
    spatial_scale=data['spatial_scale']
    gram = [[IV.exact(0) for _ in range(4)] for _ in range(4)]
    residual2 = IV.exact(0)
    max0=max1=0.0
    dmin=math.inf
    astar=min(bernstein_coefficients(data['A']))
    vstar=min(bernstein_coefficients(data['V']))
    if astar<=0 or vstar<=0:
        raise ArithmeticError('Global polynomial positivity test failed')
    edges=[IV.exact(0)]
    for i in range(1,panels):
        edges.append(sine_iv(PI*F(i,2*panels))**2)
    edges.append(IV.exact(1))
    width=PI/(2*panels)
    for i in range(panels):
        u=IV(edges[i].lo,edges[i+1].hi).intersect(IV(0.,1.))
        om=1-u
        aa=at(data['A'],u)
        dd=at(data['Dnum'],u)
        if dd.lo<=0:
            raise ArithmeticError(('Damping numerator not positive',i,dd.to_json()))
        dmin=min(dmin,(dd/aa).lo)
        zz=[at(p,u) for p in data['Z']]
        density=2*spatial_scale*om**(tail_order-3)/dd
        for j in range(4):
            for k in range(j+1):
                prod=zz[j]**2 if j==k else zz[j]*zz[k]
                gram[j][k]+=width*density*prod
        rb=at(data['rbar'],u)
        residual2+=width*(2/spatial_scale**3)*u**2*om**(tail_order+1)*rb**2/aa
        max0=max(max0,(spatial_scale**2*u*om**(tail_order-1)*aa**2/dd).hi)
        jn=at(data['jnum'],u)
        max1=max(max1,(om**tail_order*(aa-jn)**2/dd).hi)
    for j in range(4):
        for k in range(j):
            gram[k][j]=gram[j][k]
    a,al=data['a'],data['alpha']
    cbar=[[F(1),-al,F(0),-al],[-al,F(0),F(0),F(0)],
          [F(0),F(0),F(0),-a],[-al,F(0),-a,F(0)]]
    ci=inverse_rational(cbar)
    test=[[2*PI*ci[i][j]-gram[i][j]/rank_bound
           for j in range(4)] for i in range(4)]
    pivots=interval_ldl(test)
    inertia=(sum(p.lo>0 for p in pivots),sum(p.hi<0 for p in pivots))
    if inertia!=(2,2):
        raise ArithmeticError(('Rank test has wrong inertia',inertia))
    primitive=2*a/5*sqrt_iv(IV.exact(max0)*IV.exact(max1))
    total=primitive+rank_bound
    if total.hi>=1:
        raise ArithmeticError(('Coercivity estimate did not close',total.to_json()))
    gap=(1-total)*IV.exact(dmin)
    return dict(status='CERTIFIED RATIONAL-REFERENCE LINEAR COERCIVITY',
        scope='Parameter-adjusted critical PDE linearization at the stated nonstationary reference; no exact-profile existence claim.',
        q=str(data['q']),reference='(1+3*x^2/4+q*x^4)/(1+x^2/4)^7',
        parameters={k:str(data[k]) for k in ['a','b','c','gamma','alpha']},
        panels=panels,angle_domain='[0,pi/2], x=2*tan(theta), no omitted endpoints',
        A_lower=str(astar),velocity_factor_lower=str(vstar),
        damping_lower=dmin,M0_upper=max0,M1_upper=max1,
        Gram=[[v.to_json() for v in row] for row in gram],
        rank_upper=str(rank_bound),rank_LDL_pivots=[v.to_json() for v in pivots],
        rank_inertia=list(inertia),primitive_bound=primitive.to_json(),
        scalar_sum_bound=total.to_json(),coercivity_gap_bound=gap.to_json(),
        PDE_residual_norm_bound=sqrt_iv(residual2.nonnegative()).to_json(),
        exact_polynomials={k:[str(x) for x in data[k]] for k in ['A','P','V','jnum','Dnum','rbar']})


def certify_polynomial(data,rank_bound,order=14):
    tail_order=data['tail_order']
    spatial_scale=data['spatial_scale']
    z,om=[F(0),F(1)],[F(1),F(-1)]
    aa,dd=data['A'],data['Dnum']
    max0,max1,dmin=F(13,20),F(8,5),F(19,100)
    tests={
        'A':positive_bernstein(aa),
        'velocity_factor':positive_bernstein(data['V']),
        'damping':positive_bernstein(add(dd,scale(aa,-dmin))),
        'M0':positive_bernstein(add(scale(dd,max0),
               scale(mul(mul(z,power(om,tail_order-1)),mul(aa,aa)),-spatial_scale**2))),
        'M1':positive_bernstein(add(scale(dd,max1),
               scale(mul(power(om,tail_order),power(add(aa,scale(data['jnum'],-1)),2)),-1)))
    }
    reciprocal,epsilon,reciprocal_info=reciprocal_polynomial(dd,F(3,4),order)
    squares=[spatial_scale/2*beta_integral(mul(v,v),cos_power=tail_order-3) for v in data['Z']]
    if min(squares)<=0:
        raise ArithmeticError('A squared-polynomial integral must be positive')
    gram=[[IV.exact(0) for _ in range(4)] for _ in range(4)]
    for i in range(4):
        for j in range(i+1):
            exact=spatial_scale/2*beta_integral(mul(mul(data['Z'][i],data['Z'][j]),reciprocal),cos_power=tail_order-3)
            error=epsilon*(squares[i]+squares[j])/2
            gram[i][j]=PI*IV(rational_bounds(exact-error)[0],
                            rational_bounds(exact+error)[1])
            gram[j][i]=gram[i][j]
    ar,ae,ainfo=reciprocal_polynomial(aa,F(2),36)
    residual_num=scale(mul(mul(power(z,2),power(om,tail_order+1)),
                       power(data['rbar'],2)),2/spatial_scale**3)
    residual_exact=beta_integral(mul(residual_num,ar),False)
    residual_error=ae*beta_integral(residual_num,False)
    if residual_error<0:
        raise ArithmeticError('Squared residual numerator must have nonnegative integral')
    residual2=PI*IV(rational_bounds(residual_exact-residual_error)[0],
                    rational_bounds(residual_exact+residual_error)[1])
    # A bounded-perturbation norm needed for an a-posteriori inverse bound.
    raw_max0,raw_max1=F(9,20),F(1)
    tests['raw_M0']=positive_bernstein(add([raw_max0],
            scale(mul(mul(z,power(om,tail_order-1)),aa),-spatial_scale**2)))
    tests['raw_M1']=positive_bernstein(add(scale(aa,raw_max1),
            scale(mul(power(om,tail_order),power(add(aa,scale(data['jnum'],-1)),2)),-1)))
    raw_gram=[[IV.exact(0) for _ in range(4)] for _ in range(4)]
    for i in range(4):
        for j in range(i+1):
            exact=spatial_scale/2*beta_integral(mul(mul(data['Z'][i],data['Z'][j]),ar),cos_power=tail_order-3)
            error=ae*(squares[i]+squares[j])/2
            raw_gram[i][j]=PI*IV(rational_bounds(exact-error)[0],
                                rational_bounds(exact+error)[1])
            raw_gram[j][i]=raw_gram[i][j]
    a,al=data['a'],data['alpha']
    cbar=[[F(1),-al,F(0),-al],[-al,F(0),F(0),F(0)],
          [F(0),F(0),F(0),-a],[-al,F(0),-a,F(0)]]
    ci=inverse_rational(cbar)
    test=[[2*PI*ci[i][j]-gram[i][j]/rank_bound
           for j in range(4)] for i in range(4)]
    pivots=interval_ldl(test)
    inertia=(sum(p.lo>0 for p in pivots),sum(p.hi<0 for p in pivots))
    if inertia!=(2,2):
        raise ArithmeticError(('Rank test has wrong inertia',inertia))
    primitive=2*a/5*sqrt_iv(IV.exact(max0*max1))
    total=primitive+rank_bound
    if total.hi>=1:
        raise ArithmeticError('Coercivity estimate did not close')
    raw_stretch=sqrt_iv(IV.exact(raw_max0))
    raw_primitive=2*a/5*sqrt_iv(IV.exact(raw_max0*raw_max1))
    raw_trace=al/PI*sqrt_iv(raw_gram[0][0]*raw_gram[1][1])
    raw_b=al**2*raw_gram[0][0]+2*al*a*raw_gram[0][2]+a**2*raw_gram[2][2]
    raw_augmented=sqrt_iv(raw_gram[3][3]*raw_b)/PI
    raw_linear=raw_stretch+raw_primitive+raw_trace
    # Frozen transport bounds for q=Phi(f0)-f0, obtained from its PDE defect.
    # In W coordinates, T0 qW=-F0. The extra weight (1+x^2/spatial_scale^2)^3
    # has damping Dhat-3*a*P*u.
    high_damping=F(3,20)
    high_num=add(dd,scale(mul(mul(data['P'],z),aa),-3*a))
    tests['high_transport_damping']=positive_bernstein(
        add(high_num,scale(aa,-high_damping)))
    high_residual_num=scale(mul(mul(power(z,2),power(om,tail_order-2)),
                               power(data['rbar'],2)),2/spatial_scale**3)
    high_exact=beta_integral(mul(high_residual_num,ar),False)
    high_error=ae*beta_integral(high_residual_num,False)
    high_residual2=PI*IV(rational_bounds(high_exact-high_error)[0],
                         rational_bounds(high_exact+high_error)[1])
    high_residual=sqrt_iv(high_residual2.nonnegative())
    velocity_lower=F(tests['velocity_factor']['minimum'])
    sup_factor=sqrt_iv(3*spatial_scale**3*sqrt_iv(IV.exact(3))/(16*a*velocity_lower))
    qpoly=add(data['P'],scale(mul(mul(z,om),deriv(data['P'])),2),[-data['gamma']])
    qsup=max(abs(v) for v in bernstein_coefficients(qpoly))
    cfpoly=add(scale(data['P'],1-a),
               scale(mul(mul(z,om),deriv(data['P'])),2),[-data['gamma']])
    cfsup=max(abs(v) for v in bernstein_coefficients(cfpoly))
    residual_norm=sqrt_iv(residual2.nonnegative())
    return dict(status='CERTIFIED RATIONAL-REFERENCE LINEAR COERCIVITY',
        scope='Parameter-adjusted critical PDE linearization at the stated nonstationary reference; no exact-profile existence claim.',
        method='Exact rational polynomial identities and complete beta moments; no quadrature or spatial mesh.',
        q=str(data['q']),reference='(1+3*x^2/4+q*x^4)/(1+x^2/4)^7',
        parameters={k:str(data[k]) for k in ['a','b','c','gamma','alpha']},
        polynomial_positivity=tests,reciprocal=reciprocal_info,
        residual_reciprocal=ainfo,damping_lower=str(dmin),
        M0_upper=str(max0),M1_upper=str(max1),
        Gram=[[v.to_json() for v in row] for row in gram],
        rank_upper=str(rank_bound),rank_LDL_pivots=[v.to_json() for v in pivots],
        rank_inertia=list(inertia),primitive_bound=primitive.to_json(),
        scalar_sum_bound=total.to_json(),
        coercivity_gap_bound=((1-total)*dmin).to_json(),
        PDE_residual_norm_bound=sqrt_iv(residual2.nonnegative()).to_json(),
        bounded_nonlocal_part={
            'raw_M0_upper':str(raw_max0),'raw_M1_upper':str(raw_max1),
            'raw_Gram':[[v.to_json() for v in row] for row in raw_gram],
            'L0_upper':raw_linear.hi,
            'M0_upper':(raw_linear+raw_augmented).hi,
            'definition':'M0=-a0*U0*d/dx+(U0prime-gamma0)+R0; this bounds R0 only, excluding local multiplication.'},
        frozen_transport_defect={
            'high_damping_lower':str(high_damping),
            'local_multiplier_abs_upper':str(qsup),
            'f_multiplier_abs_upper':str(cfsup),
            'weighted_PDE_residual_norm_bound':high_residual.to_json(),
            'weight':'rho_high=rho0*(1+x^2/scale^2)^3',
            'Phi_minus_f0_X_norm_upper':(residual_norm/dmin).hi,
            'aU_dqW_norm_upper':((1+qsup/dmin)*residual_norm).hi,
            'xP_dqf_norm_upper':((1+cfsup/dmin)*residual_norm/a).hi,
            'Phi_minus_f0_over_sqrt_f0_sup_upper':
                (sup_factor*high_residual/(2*sqrt_iv(IV.exact(high_damping)))).hi,
            'convention':'X is the full-line f-variable norm int |v|^2/(x^4*f0); qW=-x*(Phi(f0)-f0).'},
        exact_polynomials={k:[str(x) for x in data[k]]
                           for k in ['A','P','V','jnum','Dnum','rbar']})


def add_fixed_a_certificate(result,data):
    # Removing the eB term leaves the same local damping and primitive,
    # and the 2x2 trace matrix with coefficient [[1,-alpha],[-alpha,0]].
    gram=[[IV(*v) for v in row] for row in result['Gram']]
    alpha=data['alpha']
    trace=gram[0][0]-2*alpha*gram[0][1]
    determinant=(gram[0][0]*gram[1][1]-gram[0][1]**2).nonnegative()
    discriminant=trace**2+4*alpha**2*determinant
    rank=(trace+sqrt_iv(discriminant))/(4*PI)
    rank=rank.nonnegative()
    primitive=IV(*result['primitive_bound'])
    total=rank+primitive
    if total.hi>=1:
        raise ArithmeticError('Fixed-a linear coercivity failed')
    gap=(1-total)*F(result['damping_lower'])
    result['fixed_a_L0']={
        'trace_rank_bound':rank.to_json(),
        'scalar_sum_bound':total.to_json(),
        'coercivity_gap_bound':gap.to_json()}


def certify_charts(data,panels,rank_bound,chart_count=96,precision=180,
                   damping_lower=F(9,100),high_lower=F(9,100)):
    """Complete 1D interval integration of exact rational polynomials.

    Directed-decimal chart conversion and outward binary64 Taylor bounds
    enclose each entire angle cell. No endpoint or tail is omitted.
    """
    # This is the method selected by reproduce.py for the degree-96 Q.
    # x=s*tan(theta), u=sin(theta)^2 compactifies the half-line to u in [0,1].
    order,s=data['tail_order'],data['spatial_scale']
    a,al=data['a'],data['alpha']
    u_poly,om_poly=[F(0),F(1)],[F(1),F(-1)]
    aa,dd=data['A'],data['Dnum']
    dp=scale(mul(mul(u_poly,om_poly),deriv(data['P'])),2)
    highnum=add(dd,scale(mul(mul(data['P'],u_poly),aa),-3*a))
    polynomials={
        'A':aa,'V':data['V'],'jbar':data['jnum'][1:],
        'Ebar':scale(data['Z'][3],s**2),
        'Dnum':dd,'rbar':data['rbar'],
        'gap':add(dd,scale(aa,-damping_lower)),
        'highgap':add(highnum,scale(aa,-high_lower)),
        'QW':add(data['P'],dp,[-data['gamma']]),
        'Cf':add(scale(data['P'],1-a),dp,[-data['gamma']]),
    }
    one_minus_f=add([F(1)],scale(mul(power(om_poly,order),aa),-1))
    assert one_minus_f[0]==0
    polynomials['unit_envelope']=one_minus_f[1:]
    # These exact polynomial comparisons imply the simple global
    # envelopes used by the nonlinear theorem and its potential bound.
    polynomials['rational_envelope']=add([F(4)],scale(
        mul(aa,power([F(1),s**2/4-1],5)),-1))
    exponent=50
    polynomials['gaussian_envelope']=add(
        mul(aa,power([F(1),s**2/(2*exponent)-1],exponent)),
        scale(power(om_poly,exponent-order),-F(1,10)))
    polynomials['gaussian_tail_derivative']=add(scale(aa,s**2),
        scale(mul(om_poly,data['jnum'][1:]),-1))
    polynomials['potential_lower']=add(
        mul([F(1),s**2-1],data['V']),[-F(2,5)])
    polynomials['potential_upper']=add([F(3,4)],
        scale(mul([F(1),s**2-1],data['V']),-1))
    dp_scaled=mul(mul(om_poly,deriv(data['P'])),[F(1),s**2-1])
    polynomials['P_derivative_plus']=add([s**2],dp_scaled)
    polynomials['P_derivative_minus']=add([s**2],scale(dp_scaled,-1))
    gap_b=add([data['b']],scale(data['P'],-1))
    assert gap_b[0]==0
    polynomials['P_quadratic_gap']=add(mul(gap_b[1:],[F(1),s**2-1]),[-s**2/5])
    reg=add(mul(om_poly,scale(gap_b,-1)),[F(0),data['c']*s**2/3])
    assert reg[0]==reg[1]==0
    reg=mul(om_poly,reg[2:])
    polynomials['P_origin_plus']=add([s**4],reg)
    polynomials['P_origin_minus']=add([s**4],scale(reg,-1))
    nodes=chart_nodes(chart_count)
    print('Preparing outward polynomial charts',flush=True)
    cp={key:ChartPolynomial(p,nodes,precision) for key,p in polynomials.items()}
    print('Integrating complete angle interval',flush=True)
    edges=[IV.exact(0)]+[sine_iv(PI*F(i,2*panels))**2
                         for i in range(1,panels)]+[IV.exact(1)]
    # 'width' encloses each exact angle-cell width. Each outward u interval
    # below covers the entire cell, including the first and last endpoints.
    width=PI/(2*panels)
    gram=[[IV.exact(0) for _ in range(4)] for _ in range(4)]
    raw=[[IV.exact(0) for _ in range(4)] for _ in range(4)]
    residual2=IV.exact(0)
    high2=IV.exact(0)
    max0=max1=raw0=raw1=qsup=cfsup=0.
    astar=vstar=math.inf
    pmin=math.inf
    pmax=ptail=0.
    fmax=0.
    sj2=[0.,0.,0.]
    sd2=cp2=cr2=j0=0.
    np2=nr2=IV.exact(0)
    for i in range(panels):
        u=IV(edges[i].lo,edges[i+1].hi).intersect(IV(0.,1.))
        om=1-u
        av=cp['A'](u)
        vv=cp['V'](u)
        if av.lo<=0 or vv.lo<=0:
            raise ArithmeticError(('Positive profile/velocity unresolved',i,av.to_json(),vv.to_json()))
        astar=min(astar,av.lo)
        vstar=min(vstar,vv.lo)
        for label in ['gap','highgap']:
            test=cp[label](u)
            if test.lo<0:
                raise ArithmeticError(('Positive damping gap unresolved',label,i,test.to_json()))
        labels=['unit_envelope','rational_envelope','potential_lower','potential_upper',
                'P_derivative_plus','P_derivative_minus','P_quadratic_gap']
        if u.lo<=float(F(9)/(s**2+9)):
            labels.append('gaussian_envelope')
        if u.hi>=float(F(9)/(s**2+9)):
            labels.append('gaussian_tail_derivative')
        if u.lo<=float(1/(16*s**2+1)):
            labels.extend(['P_origin_plus','P_origin_minus'])
        for label in labels:
            test=cp[label](u)
            if test.lo<0:
                raise ArithmeticError(('Reference envelope unresolved',label,i,test.to_json()))
        # Intersect with the damping lower bound already proved above;
        # this sharpens the denominator without adding an assumption.
        dv=cp['Dnum'](u).intersect(IV((damping_lower*av).lo,math.inf))
        jbar=cp['jbar'](u)
        jn=u*jbar
        zv=[om*av,om**2*jbar/s**2,s**2*u*av,cp['Ebar'](u)/s**2]
        density=2*s*om**(order-3)
        # Multiplying a full-cell integrand enclosure by the angle width
        # encloses the integral. The factor 2 includes the other half-line.
        # 'gram' uses damping weight; 'raw' bounds the bounded perturbation.
        for j in range(4):
            for k in range(j+1):
                prod=zv[j]**2 if j==k else zv[j]*zv[k]
                gram[j][k]+=width*density*prod/dv
                raw[j][k]+=width*density*prod/av
        rb=cp['rbar'](u)
        # The origin and infinity factors have been canceled algebraically;
        # both residual integrands remain defined on the closed interval.
        common=width*(2/s**3)*u**2*rb**2/av
        residual2+=common*om**(order+1)
        high2+=common*om**(order-2)
        val0=s**2*u*om**(order-1)*av
        val1=om**order*(av-jn)**2/av
        raw0=max(raw0,val0.hi)
        raw1=max(raw1,val1.hi)
        max0=max(max0,(val0*av/dv).hi)
        max1=max(max1,(val1*av/dv).hi)
        qsup=max(qsup,cp['QW'](u).absmax())
        cfsup=max(cfsup,cp['Cf'](u).absmax())
        pscaled=(1+(s**2-1)*u)*vv
        pmin=min(pmin,pscaled.lo)
        pmax=max(pmax,pscaled.hi)
        if u.hi>=float(F(36)/(s**2+36)):
            ptail=max(ptail,(s**2*u*vv).hi)
        fmax=max(fmax,(om**order*av).hi)
        for j in range(1,4):
            sj2[j-1]=max(sj2[j-1],(s**(2*j)*u**j*om**(order-j)*av).hi)
        sd2=max(sd2,(s**4*u**2*om**(order-1)*av/(a**2*vv**2)).hi)
        cp2=max(cp2,(s**4*u**2*om/(a**2*vv**2*(1+(s**2-1)*u)**2)).hi)
        cr2=max(cr2,(om/(a**2*vv**2)).hi)
        j0=max(j0,(om*vv*(jn/av-6)).absmax())
        np2+=width*2*s*om**(order+1)*(av-jn)**2/(av*(1+(s**2-1)*u)**2)
        nr2+=width*(2/s**3)*om**(order+1)*jbar**2/av
    for j in range(4):
        for k in range(j):
            gram[k][j]=gram[j][k]
            raw[k][j]=raw[j][k]
    cbar=[[F(1),-al,F(0),-al],[-al,F(0),F(0),F(0)],
          [F(0),F(0),F(0),-a],[-al,F(0),-a,F(0)]]
    ci=inverse_rational(cbar)
    # The four-dimensional inertia test bounds the finite-rank energy
    # contribution; it is not a spatial discretization of the PDE operator.
    pivots=interval_ldl([[2*PI*ci[i][j]-gram[i][j]/rank_bound
                         for j in range(4)] for i in range(4)])
    inertia=(sum(v.lo>0 for v in pivots),sum(v.hi<0 for v in pivots))
    if inertia!=(2,2):
        raise ArithmeticError(('Rank test has wrong inertia',inertia))
    primitive=2*a/5*sqrt_iv(IV.exact(max0)*IV.exact(max1))
    total=primitive+rank_bound
    if total.hi>=1:
        raise ArithmeticError(('Coercivity bound failed',total.to_json()))
    rnorm=sqrt_iv(residual2.nonnegative())
    hnorm=sqrt_iv(high2.nonnegative())
    stretch=sqrt_iv(IV.exact(raw0))
    primraw=2*a/5*sqrt_iv(IV.exact(raw0)*IV.exact(raw1))
    trace=al/PI*sqrt_iv(raw[0][0]*raw[1][1])
    braw=al**2*raw[0][0]+2*al*a*raw[0][2]+a**2*raw[2][2]
    augraw=sqrt_iv(raw[3][3]*braw)/PI
    flux=sqrt_iv(3*s**3*sqrt_iv(IV.exact(3))/(16*a*IV.exact(vstar)))
    return dict(status='CERTIFIED RATIONAL-REFERENCE LINEAR COERCIVITY',
        scope='Nonstationary reference linearization and residual bounds; exact-profile existence requires the separate nonlinear theorem.',
        method='Directed-decimal dyadic polynomial charts and complete one-dimensional outward interval quadrature.',
        parameters={key:str(data[key]) for key in ['a','b','c','gamma','alpha']},
        panels=panels,charts=chart_count,chart_decimal_precision=precision,
        angle_domain='[0,pi/2], x=scale*tan(theta), no omitted endpoints',
        A_lower=astar,velocity_factor_lower=vstar,
        damping_lower=str(damping_lower),M0_upper=max0,M1_upper=max1,
        Gram=[[v.to_json() for v in row] for row in gram],
        rank_upper=str(rank_bound),rank_LDL_pivots=[v.to_json() for v in pivots],
        rank_inertia=list(inertia),primitive_bound=primitive.to_json(),
        scalar_sum_bound=total.to_json(),
        coercivity_gap_bound=((1-total)*damping_lower).to_json(),
        PDE_residual_norm_bound=rnorm.to_json(),
        input_envelopes={'f_upper':fmax,'P_times_1_plus_x2_lower':pmin,
                         'P_times_1_plus_x2_upper':pmax,'x2P_for_x_ge_6_upper':ptail,
                         'exact_global_bounds':['f<=1','f<=4*(1+x^2/4)^(-5)',
                             'f>=exp(-x^2/2)/10','2/(5*(1+x^2))<=P<=3/(4*(1+x^2))',
                             '|x*Pprime|<=2*x^2/(1+x^2)',
                             'b-P>=x^2/(5*(1+x^2))',
                             '|P-b+c*x^2/3|<=x^4 for |x|<=1/4']},
        stability_transfer_scalars={
            'S1_upper':sqrt_iv(IV.exact(sj2[0])).hi,
            'S2_upper':sqrt_iv(IV.exact(sj2[1])).hi,
            'S3_upper':sqrt_iv(IV.exact(sj2[2])).hi,
            'Sd_upper':sqrt_iv(IV.exact(sd2)).hi,
            'Cp_upper':sqrt_iv(IV.exact(cp2)).hi,
            'Cr_upper':sqrt_iv(IV.exact(cr2)).hi,
            'J0_upper':j0,'Np_upper':sqrt_iv(np2.nonnegative()).hi,
            'Nr_upper':sqrt_iv(nr2.nonnegative()).hi,
            'Uprime_abs_upper':(IV.exact(qsup)+data['gamma']).hi},
        bounded_nonlocal_part={'raw_M0_upper':raw0,'raw_M1_upper':raw1,
            'raw_Gram':[[v.to_json() for v in row] for row in raw],
            'L0_upper':(stretch+primraw+trace).hi,
            'M0_upper':(stretch+primraw+trace+augraw).hi},
        frozen_transport_defect={'high_damping_lower':str(high_lower),
            'local_multiplier_abs_upper':qsup,'f_multiplier_abs_upper':cfsup,
            'weighted_PDE_residual_norm_bound':hnorm.to_json(),
            'weight':'rho_high=rho0*(1+x^2/scale^2)^3',
            'Phi_minus_f0_X_norm_upper':(rnorm/damping_lower).hi,
            'aU_dqW_norm_upper':((1+qsup/damping_lower)*rnorm).hi,
            'xP_dqf_norm_upper':((1+cfsup/damping_lower)*rnorm/a).hi,
            'Phi_minus_f0_over_sqrt_f0_sup_upper':(flux*hnorm/(2*sqrt_iv(IV.exact(high_lower)))).hi,
            'convention':'Full-line X norm int |v|^2/(x^4*f0).'},
        exact_polynomials={key:[str(v) for v in data[key]]
                           for key in ['A','P','V','jnum','Dnum','rbar']})


def main():
    # The certified package is reproduced with --reference and --method
    # charts; the defaults retain a separate simpler-reference example.
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--q',default='9/50')
    parser.add_argument('--reference',type=Path,
        help='JSON with q_coefficients in ascending powers of z=(1+x^2/scale^2)^(-1), with scale from reference.json.')
    parser.add_argument('--panels',type=int,default=4096)
    parser.add_argument('--method',choices=['polynomial','panels','charts'],default='polynomial')
    parser.add_argument('--charts',type=int,default=96)
    parser.add_argument('--precision',type=int,default=180)
    parser.add_argument('--damping-lower',default='9/100')
    parser.add_argument('--high-damping-lower',default='9/100')
    parser.add_argument('--reciprocal-order',type=int,default=14)
    parser.add_argument('--rank-bound',default='3/5')
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    if args.reference:
        candidate=json.loads(args.reference.read_text())
        data=reference_Q(candidate['q_coefficients'],tail_order=candidate.get('k',5),
                         spatial_scale=F(candidate.get('scale','2')))
    else:
        data=reference(F(args.q))
    if args.method=='polynomial':
        result=certify_polynomial(data,F(args.rank_bound),args.reciprocal_order)
    elif args.method=='charts':
        result=certify_charts(data,args.panels,F(args.rank_bound),args.charts,args.precision,
                              F(args.damping_lower),F(args.high_damping_lower))
    else:
        result=certify(data,args.panels,F(args.rank_bound))
    result.update(reference_metadata(data))
    add_fixed_a_certificate(result,data)
    if args.reference:
        result['reference_path']=str(args.reference)
        result['reference_sha256']=hashlib.sha256(args.reference.read_bytes()).hexdigest()
    result['source_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    result['arithmetic_sha256']=hashlib.sha256(Path(__file__).with_name('interval.py').read_bytes()).hexdigest()
    if args.output:
        args.output.parent.mkdir(parents=True,exist_ok=True)
        args.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items()
                      if k not in ('Gram','exact_polynomials','polynomial_positivity')},indent=2))


if __name__=='__main__':
    main()
