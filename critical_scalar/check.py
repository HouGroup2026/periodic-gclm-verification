#!/usr/bin/env python3
"""Exact-rational assembly of the scalar critical-profile existence proof.

This checker verifies provenance and all numerical implications of the
analytic Newton and form-perturbation lemmas. Re-running verify.py independently
recomputes the scalar continuum enclosures; this checker does not discretize
an operator or infer an enclosure from sampled values.
"""
import argparse
import hashlib
import json
from fractions import Fraction as F
from pathlib import Path

ROOT=Path(__file__).resolve().parent

def q(x):
    # JSON floats encode recorded bounds: retain their exact binary rational
    # values. Strings such as '9/100' are already exact rational constants.
    return F.from_float(x) if isinstance(x,float) else F(x)

def require(condition,message):
    if not condition:
        raise ArithmeticError(message)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--report',type=Path)
    args=parser.parse_args()
    # Integrity ties this assembly to the recorded reference, arithmetic,
    # and verifier. A full rerun of verify.py establishes the enclosures anew.
    manifest=json.loads((ROOT/'manifest.json').read_text())
    for name,wanted in manifest['files'].items():
        require(hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==wanted,
                'Manifest mismatch: '+name)
    x=json.loads((ROOT/'scalar.json').read_text())
    ref=json.loads((ROOT/'reference.json').read_text())
    require(x['source_sha256']==manifest['files']['verify.py'],'Verifier provenance')
    require(x['arithmetic_sha256']==manifest['files']['interval.py'],'Arithmetic provenance')
    require(x['reference_sha256']==manifest['files']['reference.json'],'Reference provenance')
    require(ref['k']==5 and q(ref['scale'])==5,'Reference coordinate')
    require(ref['q_coefficients']==x['q_coefficients'],'Exact coefficient list')
    require(len(ref['q_coefficients'])==97,'Reference polynomial degree')
    require(x['panels']==4096 and x['charts']==96 and x['chart_decimal_precision']==180,
            'Complete scalar enclosure configuration')
    require(x['rank_inertia']==[2,2],'Augmented rank inertia')
    required_bounds={
        'f<=1','f<=4*(1+x^2/4)^(-5)','f>=exp(-x^2/2)/10',
        '2/(5*(1+x^2))<=P<=3/(4*(1+x^2))',
        '|x*Pprime|<=2*x^2/(1+x^2)',
        'b-P>=x^2/(5*(1+x^2))',
        '|P-b+c*x^2/3|<=x^4 for |x|<=1/4'}
    require(required_bounds<=set(x['input_envelopes']['exact_global_bounds']),
            'Missing exact global reference comparisons')
    # Use lower endpoints for positive gaps and upper endpoints for errors;
    # every subsequent comparison is performed with Fraction arithmetic.
    a,b,c=(q(x['parameters'][k]) for k in ('a','b','c'))
    require(a==3*c/(6*b+c),'Critical parameter feedback')
    env=x['input_envelopes']; raw=x['bounded_nonlocal_part']
    frozen=x['frozen_transport_defect']; ts=x['stability_transfer_scalars']
    E0=q(x['PDE_residual_norm_bound'][1])
    E3=q(frozen['weighted_PDE_residual_norm_bound'][1])
    etaM=q(x['coercivity_gap_bound'][0]); etaL=q(x['fixed_a_L0']['coercivity_gap_bound'][0])
    R0=q(raw['M0_upper']); dT=q(x['damping_lower']); d3=q(frozen['high_damping_lower'])
    require(dT>=F(9,100) and d3>=F(9,100),'Frozen transport damping')
    require(E0<F(1721,10**21) and E3<F(8,10**17),'Residual bounds')
    require(etaM>F(1095,100000) and etaL>F(63,1000),'Reference coercivity')
    require(R0<F(1542,1000),'Bounded augmented part')
    require(q(env['x2P_for_x_ge_6_upper'])<F(44,100),'Far potential envelope')
    require(q(raw['raw_M0_upper'])<1,'The x sqrt(f0) multiplier')

    # Full-line moment duals. pi>3 suffices for Cb,Cc<=2.
    require(q(raw['raw_Gram'][2][2][1])<36,'Cb<=2')
    require(q(raw['raw_Gram'][0][0][1])<36,'Cc<=2')
    Cb=Cc=F(2); CP=F(400); Ca=F(4); CD=F(304)
    # rB is the surrounding ball on which the analytic estimates hold;
    # r is the smaller Newton radius. Gamma and Cimg come from those lemmas.
    rB=F(1,10**5); r=F(1,10**15); Gamma=F(10**10); Cimg=F(4*10**7)
    bmin,bmax=b-Cb*rB,b+Cb*rB
    cmin,cmax=c-Cc*rB,c+Cc*rB
    amin=3*cmin/(6*bmax+cmin); amax=3*cmax/(6*bmin+cmax)
    require(F(61,100)<bmin<bmax<F(62,100),'Signed-ball b range')
    require(F(1)<cmin<cmax<F(6,5),'Signed-ball c range')
    require(F(689,1000)<amin<amax<F(690,1000),'Signed-ball critical parameter')
    require(18*(bmax*Cc+cmax*Cb)/(6*bmin+cmin)**2<Ca,'Parameter derivative bound')
    require(rB*CP<1 and CD*rB<F(1,5),'Positive potential and g<=1')
    require((1-rB*CP)*F(2,5)/bmax>F(2,5),'Signed-ball lower normalized potential')
    require((1+rB*CP)*F(3,4)/bmin<F(5,4),'Signed-ball upper normalized potential')
    require((1+rB*CP)*q(env['x2P_for_x_ge_6_upper'])<F(47,100),
            'Signed-ball far potential')
    require((1-amax)/amax>F(43,100),'Positive Gaussian exponent')
    require(F(43,100)*F(3,5)/(2*F(47,100))>F(27,100),
            'Gaussian exponent in analytic envelope lemma')
    # These comparisons verify the hypotheses of the proved Gamma and Cimg bounds.

    qX=q(frozen['Phi_minus_f0_X_norm_upper'])
    qprime=q(frozen['xP_dqf_norm_upper'])
    qsup=q(frozen['Phi_minus_f0_over_sqrt_f0_sup_upper'])
    deltaK=(Ca+a*CP)*qprime+Ca*qX+(1-a)*F(402)*qX+F(7,5)*qsup
    require(deltaK<F(3,10**14),'Bounded correction to augmented derivative')
    kappa=etaM-deltaK
    beta=1+(R0+deltaK)/kappa
    etaN=E0/kappa
    require(beta<142 and etaN<F(158,10**18),'Newton inverse and defect')
    # invariance<r maps the closed Newton ball into itself; contraction<1
    # makes the Newton map a contraction on that ball.
    invariance=etaN+beta*Gamma*r*r/2
    contraction=beta*Gamma*r
    require(r<rB and invariance<r and contraction<1,'Newton radius inequalities')

    Hq=(1+q(frozen['f_multiplier_abs_upper'])/d3)*E3
    A=qsup+Cimg*r; H3=Hq+Cimg*r
    require(A<F(41,10**9) and H3<F(41,10**9),'Strong image closeness')
    aplus=F(7,10); alplus=F(2,5); dplus=F(2,5)
    require(amax<aplus and (3-amin)/6<alplus and 1-amin<dplus,'Rate envelopes')
    # Transfer the fixed-a quadratic-form bound from the rational reference
    # to the exact profile using the proved strong image estimates.
    s={name:q(value) for name,value in ts.items()}
    Hv=(s['S2_upper']+s['S3_upper'])*r+s['Sd_upper']*H3
    local=(1+aplus/2)*Hv+Ca*r*(b+s['Uprime_abs_upper']/2+s['J0_upper']/2)
    local+=dplus*Cb*r+aplus*CP*r*s['J0_upper']/2
    # sqrt(b/pi)<1 follows from b<1 and pi>3; using 1 is a safe rational bound.
    nonlocal_error=s['S1_upper']*A+CD*(Ca*r*s['Np_upper']+aplus*(r+s['Cp_upper']*H3))
    nonlocal_error+=(Ca*r/6)*s['Nr_upper']+alplus*s['Cr_upper']*H3
    epsilon=local+nonlocal_error
    require(epsilon<F(1,1000),'Exact-profile form perturbation')
    require(etaL-epsilon>F(1,20),'Exact-profile fixed-a coercivity')
    # Float conversion below is for the readable report only. No rounded
    # report value is used in any of the inequalities checked above.
    report={
        'status':'PASS: exact critical profile and fixed-parameter coercivity',
        'scope':'One profile and its selected a; analytic periodic transfer gives smooth periodic blowup.',
        'norm':'Full-line X=L2(dx/(x^4*f0)); rho0=1/(x^6*f0)',
        'enclosing_radius':str(rB),'Newton_radius':str(r),
        'C_P':str(CP),'C_D':str(CD),'Hessian_upper':str(Gamma),'image_graph_upper':str(Cimg),
        'PDE_residual_upper':float(E0),'high_PDE_residual_upper':float(E3),
        'augmented_correction_upper':float(deltaK),'Newton_inverse_upper':float(beta),
        'Newton_defect_upper':float(etaN),'Newton_image_radius_upper':float(invariance),
        'Newton_contraction_upper':float(contraction),
        'relative_point_error_upper':float(A),'high_graph_error_upper':float(H3),
        'fixed_a_form_error_upper':float(epsilon),'fixed_a_gap_lower':float(etaL-epsilon),
        'proved_profile_parameter_interval':['689/1000','690/1000'],
        'proved_fixed_a_coercivity':'1/20',
        'arithmetic':'All checks above use exact rational arithmetic; displayed decimals summarize passed inequalities.'}
    if args.report:
        args.report.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))

if __name__=='__main__':
    main()
