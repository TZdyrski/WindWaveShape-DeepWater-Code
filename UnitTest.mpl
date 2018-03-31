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
read("VanDerPol.mpl"):
read("Duffing.mpl"):
read("StokesWaves.mpl"):

interface(ansi=true, errorbreak=2):

# Test TruncateExpr
Test(MultipleScales:-TruncateExpr(epsilon^3*F(x) + epsilon*G(x) = epsilon^2*7,
  2), epsilon*G(x) = epsilon^2*7, label="TruncateExpr Test 1"):
Test(MultipleScales:-TruncateExpr(a + g*x + g^2 + F(g^5) - g^4*y, 3,
  'expansion_var'=g), a + g*x + g^2 + F(0), label="TruncateExpr Test 2"):

# Test SolveSystem using 1st order Duffing oscillator
pdes := [{y__0(t__0,t__1)+Diff(Diff(y__0(t__0,t__1),t__0),t__0) = 0},
{y__0(t__0,t__1)^3*nu+y__1(t__0,t__1)+2*Diff(Diff(y__0(t__0,t__1),t__0),t__1)+Diff(Diff
(y__1(t__0,t__1),t__0),t__0) = 0}]:

trial_functions := {y__0(t__0,t__1) =
`R__0,1`*cos(theta(t__0,t__1))+`S__0,1`*sin(theta(t__0,t__1)),
y__1(t__0,t__1) = `R__1,1`*cos(
theta(t__0,t__1))+`R__1,2`*cos(2*theta(t__0,t__1))+`R__1,3`*cos(3*theta(t__0,t__1))+`S__1,1`*sin(theta(t__0,t__1))+`S__1,2`*sin(2*theta(t__0,t__1))+
`S__1,3`*sin(3*theta(t__0,t__1))}:

orth_basis := {cos(2*theta(t__0,t__1)),
cos(3*theta(t__0,t__1)), cos(theta(t__0,t__1)), sin(2*theta(t__0,t__1)),
sin(3*theta(
t__0,t__1)), sin(theta(t__0,t__1))}:

const := {a, nu}:
assumptions := {`S__0,1` = 0, diff(theta(t__0,t__1),t__0) = 1, `R__0,1` <> 0}:
exclude_vars := {theta( t__0,t__1)}:

Test(MultipleScales:-SolveSystem(convert(pdes,list), trial_functions,
  orth_basis, const, 'assumptions'=assumptions,
  'exclude_vars'=exclude_vars),
[y__0(t__0,t__1) = `R__0,1`*cos(theta(t__0,t__1)), y__1(t__0,t__1) =
`R__1,1`*cos(theta(t__0,t__1))+1/32*`R__0,1`^3*nu*cos(3*theta(t__0,t__1))+
`S__1,1`*sin(theta(t__0,t__1)), theta(t__0,t__1) =
t__0+3/8*`R__0,1`^2*nu*t__1+_C1], label="1st-Order Duffing Test"):

# Test ICs for SolveSystem using 3rd order Duffing oscillator
pdes := [{Diff(Diff(y__0(t__0,t__1,t__2,t__3),t__0),t__0)+y__0(t__0,t__1,t__2,t__3)
= 0},
{y__0(t__0,t__1,t__2,t__3)^3*nu+Diff(Diff(y__1(t__0,t__1,t__2,t__3)
,t__0),t__0)+2*Diff(Diff(y__0(t__0,t__1,t__2,t__3),t__0),t__1)+y__1(t__0,t__1,t__2,t__3)
= 0}, {3*nu*y__0(t__0,t__1,t__2,t__3)^2*y__1(t__0,t__1,t__2,
t__3)+Diff(Diff(y__2(t__0,t__1,t__2,t__3),t__0),t__0)+2*Diff(Diff(y__0(t__0,t__1,t__2,t__3),t__0),t__2)+Diff(Diff(y__0(t__0,t__1,t__2,t__3),t__1),
t__1)+2*Diff(Diff(y__1(t__0,t__1,t__2,t__3),t__0),t__1)+y__2(t__0,t__1,t__2,t__3)
= 0}, {3*nu*y__0(t__0,t__1,t__2,t__3)^2*y__2(t__0,t__1,t__2,t__3)+3
*y__0(t__0,t__1,t__2,t__3)*y__1(t__0,t__1,t__2,t__3)^2*nu+2*Diff(Diff(y__2(t__0,t__1,t__2,t__3),t__0),t__1)+Diff(Diff(y__3(t__0,t__1,t__2,t__3),t__0)
,t__0)+2*Diff(Diff(y__0(t__0,t__1,t__2,t__3),t__0),t__3)+2*Diff(Diff(y__0(t__0,t__1,t__2,t__3),t__1),t__2)+2*Diff(Diff(y__1(t__0,t__1,t__2,t__3),t__0
),t__2)+Diff(Diff(y__1(t__0,t__1,t__2,t__3),t__1),t__1)+y__3(t__0,t__1,t__2,t__3)
= 0}]:
trial_functions := {y__0(t__0,t__1,t__2,t__3) = `R__0,1`*cos(theta(t__0,t__1,
t__2,t__3))+`S__0,1`*sin(theta(t__0,t__1,t__2,t__3)),
y__1(t__0,t__1,t__2,t__3) =
`R__1,1`*cos(theta(t__0,t__1,t__2,t__3))+`R__1,2`*cos(2*theta(t__0,
t__1,t__2,t__3))+`R__1,3`*cos(3*theta(t__0,t__1,t__2,t__3))+`S__1,1`*sin(theta(t__0,t__1,t__2,t__3))+`S__1,2`*sin(2*theta(t__0,t__1,t__2,t__3))+
`S__1,3`*sin(3*theta(t__0,t__1,t__2,t__3)), y__2(t__0,t__1,t__2,t__3) =
`R__2,1`*cos(theta(t__0,t__1,t__2,t__3))+`R__2,2`*cos(2*theta(t__0,t__1,t__2,
t__3))+`R__2,3`*cos(3*theta(t__0,t__1,t__2,t__3))+`R__2,4`*cos(4*theta(t__0,t__1,t__2,t__3))+`R__2,5`*cos(5*theta(t__0,t__1,t__2,t__3))+`S__2,1`*sin(
theta(t__0,t__1,t__2,t__3))+`S__2,2`*sin(2*theta(t__0,t__1,t__2,t__3))+`S__2,3`*sin(3*theta(t__0,t__1,t__2,t__3))+`S__2,4`*sin(4*theta(t__0,t__1,t__2
,t__3))+`S__2,5`*sin(5*theta(t__0,t__1,t__2,t__3)),
y__3(t__0,t__1,t__2,t__3) =
`R__3,1`*cos(theta(t__0,t__1,t__2,t__3))+`R__3,2`*cos(2*theta(t__0,
t__1,t__2,t__3))+`R__3,3`*cos(3*theta(t__0,t__1,t__2,t__3))+`R__3,4`*cos(4*theta(t__0,t__1,t__2,t__3))+`R__3,5`*cos(5*theta(t__0,t__1,t__2,t__3))+
`R__3,6`*cos(6*theta(t__0,t__1,t__2,t__3))+`R__3,7`*cos(7*theta(t__0,t__1,t__2,t__3))+`S__3,1`*sin(theta(t__0,t__1,t__2,t__3))+`S__3,2`*sin(2*theta(
t__0,t__1,t__2,t__3))+`S__3,3`*sin(3*theta(t__0,t__1,t__2,t__3))+`S__3,4`*sin(4*theta(t__0,t__1,t__2,t__3))+`S__3,5`*sin(5*theta(t__0,t__1,t__2,t__3)
)+`S__3,6`*sin(6*theta(t__0,t__1,t__2,t__3))+`S__3,7`*sin(7*theta(t__0,t__1,t__2,t__3))}:

orth_basis := {cos(2*theta(t__0,t__1,t__2,t__3)), cos(3*theta(t__0,t__1,
t__2,t__3)), cos(4*theta(t__0,t__1,t__2,t__3)),
cos(5*theta(t__0,t__1,t__2,t__3)), cos(6*theta(t__0,t__1,t__2,t__3)),
cos(7*theta(t__0,t__1,t__2,t__3
)), cos(theta(t__0,t__1,t__2,t__3)), sin(2*theta(t__0,t__1,t__2,t__3)),
sin(3*theta(t__0,t__1,t__2,t__3)), sin(4*theta(t__0,t__1,t__2,t__3)),
sin(5*
theta(t__0,t__1,t__2,t__3)), sin(6*theta(t__0,t__1,t__2,t__3)),
sin(7*theta(t__0,t__1,t__2,t__3)), sin(theta(t__0,t__1,t__2,t__3))}:

const :={a, nu}:

assumptions := {diff(theta(t__0,t__1,t__2,t__3),t__0) = 1}:
exclude_vars := {theta(t__0,t__1,t__2,t__3)}:
ICs := {Eval(y__0(t__0,t__1,t__2,t__3),theta( t__0,t__1,t__2,t__3) = 0) = a,
Eval(y__1(t__0,t__1,t__2,t__3),theta(t__0,t__1,t__2,t__3) = 0) = 0,
Eval(y__2(t__0,t__1,t__2,t__3),theta(t__0,t__1,
t__2,t__3) = 0) = 0,
Eval(y__3(t__0,t__1,t__2,t__3),theta(t__0,t__1,t__2,t__3) = 0) = 0,
Eval(D[1](y__0)(t__0,t__1,t__2,t__3),theta(t__0,t__1,t__2,
t__3) = 0) = 0,
Eval(D[1](y__1)(t__0,t__1,t__2,t__3),theta(t__0,t__1,t__2,t__3) = 0) =
0, Eval(D[1](y__2)(t__0,t__1,t__2,t__3),theta(t__0,t__1,t__2,
t__3) = 0) = 0,
Eval(D[1](y__3)(t__0,t__1,t__2,t__3),theta(t__0,t__1,t__2,t__3) = 0) =
0, Eval(D[2](y__0)(t__0,t__1,t__2,t__3),theta(t__0,t__1,t__2,
t__3) = 0) = 0,
Eval(D[2](y__1)(t__0,t__1,t__2,t__3),theta(t__0,t__1,t__2,t__3) = 0) =
0, Eval(D[2](y__2)(t__0,t__1,t__2,t__3),theta(t__0,t__1,t__2,
t__3) = 0) = 0,
Eval(D[2](y__3)(t__0,t__1,t__2,t__3),theta(t__0,t__1,t__2,t__3) = 0) =
0, Eval(D[3](y__0)(t__0,t__1,t__2,t__3),theta(t__0,t__1,t__2,
t__3) = 0) = 0,
Eval(D[3](y__1)(t__0,t__1,t__2,t__3),theta(t__0,t__1,t__2,t__3) = 0) =
0, Eval(D[3](y__2)(t__0,t__1,t__2,t__3),theta(t__0,t__1,t__2,
t__3) = 0) = 0,
Eval(D[3](y__3)(t__0,t__1,t__2,t__3),theta(t__0,t__1,t__2,t__3) = 0) =
0, Eval(D[4](y__0)(t__0,t__1,t__2,t__3),theta(t__0,t__1,t__2,
t__3) = 0) = 0,
Eval(D[4](y__1)(t__0,t__1,t__2,t__3),theta(t__0,t__1,t__2,t__3) = 0) =
0, Eval(D[4](y__2)(t__0,t__1,t__2,t__3),theta(t__0,t__1,t__2,
t__3) = 0) = 0,
Eval(D[4](y__3)(t__0,t__1,t__2,t__3),theta(t__0,t__1,t__2,t__3) = 0) =
0}:

Test(MultipleScales:-SolveSystem(convert(pdes,list), trial_functions,
  orth_basis, const, 'assumptions'=assumptions,
  'exclude_vars'=exclude_vars, 'ICs'=ICs),
[y__0(t__0,t__1,t__2,t__3) = a*cos(theta(t__0,t__1,t__2,t__3)),
y__1(t__0,t__1,t__2,t__3) =
-1/32*a^3*nu*cos(theta(t__0,t__1,t__2,t__3))+1/32*a^3*nu*
cos(3*theta(t__0,t__1,t__2,t__3)), y__2(t__0,t__1,t__2,t__3) =
23/1024*a^5*nu^2*cos(theta(t__0,t__1,t__2,t__3))-3/128*a^5*nu^2*cos(3*theta(t__0,t__1,
t__2,t__3))+1/1024*nu^2*a^5*cos(5*theta(t__0,t__1,t__2,t__3)),
y__3(t__0,t__1,t__2,t__3) =
-547/32768*a^7*nu^3*cos(theta(t__0,t__1,t__2,t__3))+297/
16384*a^7*nu^3*cos(3*theta(t__0,t__1,t__2,t__3))-3/2048*nu^3*a^7*cos(5*theta(t__0,t__1,t__2,t__3))+1/32768*nu^3*a^7*cos(7*theta(t__0,t__1,t__2,t__3))
, theta(t__0,t__1,t__2,t__3) =
t__0+3/8*a^2*nu*t__1-21/256*a^4*nu^2*t__2+81/2048*a^6*nu^3*t__3+_C1],
label="3rd-Order Duffing w/ ICs Test"):

# Test VerifySolutions using 3rd order Duffing equation
PDE := {3*nu*epsilon^3*y__0(t__0,t__1,t__2,t__3)^2*y__2(t__0,t__1,t__2,t__3)+3*y__0(t__0,t__1,t__2,t__3)*y__1(t__0,t__1,t__2,t__3)^2*epsilon^3*nu+2*Diff(
Diff(y__2(t__0,t__1,t__2,t__3),t__0),t__1)*epsilon^3+Diff(Diff(y__3(t__0,t__1,t__2,t__3),t__0),t__0)*epsilon^3+2*Diff(Diff(y__0(t__0,t__1,t__2,t__3),
t__0),t__3)*epsilon^3+2*Diff(Diff(y__0(t__0,t__1,t__2,t__3),t__1),t__2)*epsilon^3+2*Diff(Diff(y__1(t__0,t__1,t__2,t__3),t__0),t__2)*epsilon^3+Diff(
Diff(y__1(t__0,t__1,t__2,t__3),t__1),t__1)*epsilon^3+y__3(t__0,t__1,t__2,t__3)*epsilon^3+3*nu*epsilon^2*y__0(t__0,t__1,t__2,t__3)^2*y__1(t__0,t__1,
t__2,t__3)+Diff(Diff(y__2(t__0,t__1,t__2,t__3),t__0),t__0)*epsilon^2+2*Diff(Diff(y__0(t__0,t__1,t__2,t__3),t__0),t__2)*epsilon^2+Diff(Diff(y__0(t__0,
t__1,t__2,t__3),t__1),t__1)*epsilon^2+2*Diff(Diff(y__1(t__0,t__1,t__2,t__3),t__0),t__1)*epsilon^2+y__2(t__0,t__1,t__2,t__3)*epsilon^2+y__0(t__0,t__1,
t__2,t__3)^3*epsilon*nu+Diff(Diff(y__1(t__0,t__1,t__2,t__3),t__0),t__0)*epsilon+2*Diff(Diff(y__0(t__0,t__1,t__2,t__3),t__0),t__1)*epsilon+y__1(t__0,
t__1,t__2,t__3)*epsilon+Diff(Diff(y__0(t__0,t__1,t__2,t__3),t__0),t__0)+y__0(t__0,t__1,t__2,t__3)
= 0}:
solving_order := 3:
sols := [y__0(t__0,t__1,t__2,t__3) = a*cos(theta(
t__0,t__1,t__2,t__3)), y__1(t__0,t__1,t__2,t__3) =
-1/32*a^3*nu*cos(theta(t__0,t__1,t__2,t__3))+1/32*a^3*nu*cos(3*theta(t__0,t__1,t__2,t__3)),
y__2(
t__0,t__1,t__2,t__3) =
23/1024*a^5*nu^2*cos(theta(t__0,t__1,t__2,t__3))-3/128*a^5*nu^2*cos(3*theta(t__0,t__1,t__2,t__3))+1/1024*nu^2*a^5*cos(5*theta(
t__0,t__1,t__2,t__3)), y__3(t__0,t__1,t__2,t__3) =
-547/32768*a^7*nu^3*cos(theta(t__0,t__1,t__2,t__3))+297/16384*a^7*nu^3*cos(3*theta(t__0,t__1,t__2,
t__3))-3/2048*nu^3*a^7*cos(5*theta(t__0,t__1,t__2,t__3))+1/32768*nu^3*a^7*cos(7*theta(t__0,t__1,t__2,t__3)),
theta(t__0,t__1,t__2,t__3) = t__0+3/8*a^
2*nu*t__1-21/256*a^4*nu^2*t__2+81/2048*a^6*nu^3*t__3+_C1]:
replacments := {t__0 = t, t__1 = epsilon*t, t__2 = epsilon^2*t, t__3 = epsilon^3*t}:

Test(MultipleScales:-VerifySolution(PDE, solving_order, sols,
replacments), NULL, testnoerror, label="VerifySolution Test"):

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
    theta(t__0,x) = x-t__0+_C1], label="1st-Order Unforced Stokes Wave Test"):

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
    theta(t__0,t__1,x) = x-t__0+_C2], label="2nd-Order Unforced Stokes Wave Test"):

# Test default VanDerPol procedure
Test(VanDerPol(),
[Y(t) =
-2*cos(theta(t__0,t__1))+(`R__1,1`*cos(theta(t__0,t__1))+`S__1,1`*sin(theta(t__0,t__1))+1/4*nu*sin(3*theta(t__0,t__1)))*epsilon,
theta(t__0,
t__1) = t__0+_C1],
label="Default VanDerPol Procedure Test"):

# Test 3rd-order VanDerPol procedure
Test(VanDerPol(3),
[Y(t) =
-2*cos(theta(t__0,t__1,t__2,t__3))+(1/12*(-3*nu^2+32*`R__2,3`)/nu*sin(theta(t__0,t__1,t__2,t__3))+1/4*nu*sin(3*theta(t__0,t__1,t__2,t__3)))*
epsilon+(1/9*`R__2,3`*(-3*nu^2+16*`R__2,3`)/nu^2*cos(theta(t__0,t__1,t__2,t__3))+`R__2,3`*cos(3*theta(t__0,t__1,t__2,t__3))+5/96*nu^2*cos(5*theta(
t__0,t__1,t__2,t__3))+`S__2,1`*sin(theta(t__0,t__1,t__2,t__3)))*epsilon^2+(`R__3,1`*cos(theta(t__0,t__1,t__2,t__3))+3/8*`S__2,1`*nu*cos(3*theta(t__0,
t__1,t__2,t__3))+`S__3,1`*sin(theta(t__0,t__1,t__2,t__3))-1/256*(3*nu^4+512*`R__2,3`^2)/nu*sin(3*theta(t__0,t__1,t__2,t__3))-5/1152*nu*(nu^2+80*
`R__2,3`)*sin(5*theta(t__0,t__1,t__2,t__3))-7/576*nu^3*sin(7*theta(t__0,t__1,t__2,t__3)))*epsilon^3,
theta(t__0,t__1,t__2,t__3) = t__0-1/16*nu^2*t__2
+_C1],
label="3rd-Order VanDerPol Procedure Test"):

# Test 1st-order Duffing procedure
Test(Duffing(1),
[Y(t) =
a*cos(theta(t__0,t__1))+(-1/32*nu*a^3*cos(theta(t__0,t__1))+1/32*nu*a^3*cos(3*theta(t__0,t__1)))*epsilon,
theta(t__0,t__1) = t__0+3/8*nu*a^2*
t__1+_C1],
label="1st-Order Duffing Procedure Test"):

# Test 2nd-order Duffing procedure
Test(Duffing(2),
[Y(t) =
a*cos(theta(t__0,t__1,t__2))+(-1/32*nu*a^3*cos(theta(t__0,t__1,t__2))+1/32*nu*a^3*cos(3*theta(t__0,t__1,t__2)))*epsilon+(23/1024*nu^2*a^5*cos
(theta(t__0,t__1,t__2))-3/128*nu^2*a^5*cos(3*theta(t__0,t__1,t__2))+1/1024*nu^2*a^5*cos(5*theta(t__0,t__1,t__2)))*epsilon^2,
theta(t__0,t__1,t__2) =
t__0+3/8*a^2*nu*t__1-21/256*a^4*nu^2*t__2+_C1],
label="2nd-Order Duffing Procedure Test"):

# Test default StokesWaves procedure
Test(StokesWaves(),
[Eta(t,x) =
A*cos(theta(t__0,t__1,t__2,x))*epsilon+(`F__3,2`/A*sin(theta(t__0,t__1,t__2,x))+`G__3,2`/A*cos(theta(t__0,t__1,t__2,x))+1/2*A^2*cos(2*
theta(t__0,t__1,t__2,x)))*epsilon^2+(`F__3,1`*sin(theta(t__0,t__1,t__2,x))+`F__3,2`*sin(2*theta(t__0,t__1,t__2,x))+`G__3,1`*cos(theta(t__0,t__1,t__2,
x))+`G__3,2`*cos(2*theta(t__0,t__1,t__2,x))+3/8*A^3*cos(3*theta(t__0,t__1,t__2,x)))*epsilon^3,
Phi(t,x,z) = exp(z)*A*sin(theta(t__0,t__1,t__2,x))*
epsilon+(exp(z)*`G__3,2`/A*sin(theta(t__0,t__1,t__2,x))-exp(z)*`F__3,2`/A*cos(theta(t__0,t__1,t__2,x)))*epsilon^2+(exp(z)*(-1/8*A^3+`G__3,1`)*sin(
theta(t__0,t__1,t__2,x))-exp(z)*`F__3,1`*cos(theta(t__0,t__1,t__2,x)))*epsilon^3,
theta(t__0,t__1,t__2,x) = x-t__0-1/2*A^2*t__2+_C1],
label="Default StokesWaves Procedure Test"):

# Test 2nd-order StokesWaves procedure
Test(StokesWaves(2),
[Eta(t,x) =
A*cos(theta(t__0,t__1,x))*epsilon+(-`B__2,1`*sin(theta(t__0,t__1,x))+`A__2,1`*cos(theta(t__0,t__1,x))+1/2*A^2*cos(2*theta(t__0,t__1,x)))*
epsilon^2, Phi(t,x,z) =
exp(z)*A*sin(theta(t__0,t__1,x))*epsilon+(exp(z)*`A__2,1`*sin(theta(t__0,t__1,x))+exp(z)*`B__2,1`*cos(theta(t__0,t__1,x)))*
epsilon^2, theta(t__0,t__1,x) = x-t__0+_C1],
label="2nd-Order StokesWaves Procedure Test"):
