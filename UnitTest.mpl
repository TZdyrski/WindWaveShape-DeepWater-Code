#!/home/tzdyrski/bin/maple -q
#
# Unit tests for MultipleScales.mpl.
#
# Written for Maple 2017
# Thomas Zdyrski (tzdyrski@ucsd.edu)
# 19 March 2018

# Clear environment
restart:

# Load packages
with(CodeTools):
read("MultipleScales.mpl"):

interface(ansi=true, errorbreak=2):

# Test TruncateExpr
Test(MultipleScales:-TruncateExpr(e^3*F(x) + e*G(x) = e^2*7, 2), e*G(x)
  = e^2*7):
Test(MultipleScales:-TruncateExpr(a + g*x + g^2 + F(g^5) - g^4*y, 3,
  'expansion_var'=g), a + g*x + g^2 + F(0)):

## Test SolveSystem in general
#Test(MultipleScales:-SolveSystem(

# Test SolveSystem with order-1 unforced Stokes Wave
pdes := [{Diff(Diff(phi__1(t__0,x,z),x),x)+Diff(Diff(phi__1(t__0,x,z),z),z) = 0,
eta__1(t__0,x)+Diff(phi__1(t__0,x,0),t__0) = 0,
D[1](eta__1)(t__0,x)-eval
(Diff(phi__1(t__0,x,t1),t1),{t1 = 0}) = 0,
limit(Diff(phi__1(t__0,x,z),z)
,z = -infinity) = 0}]:

trial_functions := {eta__1(t__0,x) = `F__1,1`()*sin(theta(t__0,x))+
  `G__1,1`()*cos(theta(t__0,x)), phi__1(t__0,x,z) =
  exp(z)*`A__1,1`()*sin(
  theta(t__0,x))+exp(z)*`B__1,1`()*cos(theta(t__0,x))}:

orth_basis := {cos(theta(t__0,x))
, sin(theta(t__0,x))}:

consts := {h, psi__p, p}:

exclude_vars := {theta(t__0,x)}:

assumptions := {`G__1,1`() = 0, diff(theta(t__0,x),t__0) = -1,
  diff(theta( t__0,x),x) = 1, `F__1,1`() <> 0, theta(t__0,x) <> 0}:

Test(MultipleScales:-SolveSystem(pdes,trial_functions, orth_basis,
  consts, 'exclude_vars'=exclude_vars, 'assumptions'=assumptions),
  [eta__1(t__0,x) = -`B__1,1`()*sin(theta(t__0,x)),
    phi__1(t__0,x,z) = exp(z)*`B__1,1`()*cos(theta(t__0,x)),
    theta(t__0,x) = x-t__0+_C1]):

# Test SolveSystem with order-2 unforced Stokes Wave
pdes :=
[{Diff(Diff(phi__1(t__0,t__1,x,z),x),x)+Diff(Diff(phi__1(t__0,t__1,x,z),z),z)
= 0, Diff(phi__1(t__0,t__1,x,0),t__0)+eta__1(t__0,t__1,x) = 0, -eval(
Diff(phi__1(t__0,t__1,x,t1),t1),{t1 = 0})+D[1](eta__1)(t__0,t__1,x) = 0,
limit(Diff(phi__1(t__0,t__1,x,z),z),z = -infinity) = 0},
{Diff(Diff(phi__2(
t__0,t__1,x,z),x),x)+Diff(Diff(phi__2(t__0,t__1,x,z),z),z) = 0,
-eval(Diff(phi__1(t__0,t__1,x,t1),t1,t1),{t1 =
0})*eta__1(t__0,t__1,x)+Diff(phi__1(
t__0,t__1,x,0),x)*D[3](eta__1)(t__0,t__1,x)-eval(Diff(phi__2(t__0,t__1,x,t1),t1),{t1
= 0})+D[1](eta__2)(t__0,t__1,x)+D[2](eta__1)(t__0,t__1,x) = 0, 1
/2*Diff(phi__1(t__0,t__1,x,0),x)^2+1/2*eval(Diff(phi__1(t__0,t__1,x,t1),t1),{t1
= 0})^2+Diff(phi__2(t__0,t__1,x,0),t__0)+Diff(phi__1(t__0,t__1,x,0),
t__1)+eta__2(t__0,t__1,x)+eval(Diff(phi__1(t__0,t__1,x,t1),t__0,t1),{t1
= 0})*eta__1(t__0,t__1,x) = 0, limit(Diff(phi__2(t__0,t__1,x,z),z),z = -
infinity) = 0}]:

trial_functions := {eta__1(t__0,t__1,x) =
`F__1,1`(t__1)*sin(theta(t__0,t__1,x))+`G__1,1`(t__1)*cos(theta(t__0,t__1,x)),
eta__2(t__0,t__1,x) = `F__2,1`
(t__1)*sin(theta(t__0,t__1,x))+`F__2,2`(t__1)*sin(2*theta(t__0,t__1,x))+`G__2,1`(t__1)*cos(theta(t__0,t__1,x))+`G__2,2`(t__1)*cos(2*theta(t__0,t__1,x
)), phi__1(t__0,t__1,x,z) =
exp(z)*`A__1,1`(t__1)*sin(theta(t__0,t__1,x))+exp(z)*`B__1,1`(t__1)*cos(theta(t__0,t__1,x)),
phi__2(t__0,t__1,x,z) = exp(
z)*`A__2,1`(t__1)*sin(theta(t__0,t__1,x))+exp(2*z)*`A__2,2`(t__1)*sin(2*theta(t__0,t__1,x))+exp(z)*`B__2,1`(t__1)*cos(theta(t__0,t__1,x))+exp(2*z)*
`B__2,2`(t__1)*cos(2*theta(t__0,t__1,x))}:

orth_basis := {cos(2*theta(t__0,t__1,x)), cos(theta(t__0,t__1,x)),
  sin(2*theta(t__0,t__1,x)), sin(theta(t__0,t__1,x))}:

const := {h, psi__p, p}:

exclude_vars := {theta(t__0,t__1,x)}:

assumptions := {`G__1,1`(t__1) = 0, diff(theta(t__0, t__1,x),t__0) = -1,
diff(theta(t__0,t__1,x),x) = 1, `F__1,1`(t__1) <> 0, theta(t__0,t__1,x)
<> 0}:

Test(MultipleScales:-SolveSystem(pdes,trial_functions, orth_basis,
  const, 'exclude_vars'=exclude_vars, 'assumptions'=assumptions),
  [eta__1(t__0,t__1,x) = -_C1*sin(theta(t__0,t__1,x)),
    eta__2(t__0,t__1,x) =
    -`B__2,1`(t__1)*sin(theta(t__0,t__1,x)) +
    `A__2,1`(t__1)*cos(theta(t__0,t__1,x))-1/2*_C1^2*cos(2*theta(t__0,t__1,x)),
    phi__1(t__0,t__1,x,z) = exp(z)*_C1*cos(theta(t__0,t__1,x)),
    phi__2(t__0,t__1,x,z) =
    exp(z)*`A__2,1`(t__1)*sin(theta(t__0,t__1,x))+exp(z)*`B__2,1`(t__1)*cos(theta(t__0,t__1,x)),
    theta(t__0,t__1,x) = x-t__0+_C2]):

