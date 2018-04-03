#!/home/tzdyrski/bin/maple -q
#
# Solves the Stokes Wave problem using the method of multiple scales.
# Solves the irrotational Euler equations with a free surface.
#
# Written for Maple 2017
# Thomas Zdyrski (tzdyrski@ucsd.edu)
# 12 January 2018

StokesWaves := module()

export
  UnitTests,
  StokesWaves:

UnitTests := proc()

description "Run unit tests.":

# Test default StokesWaves procedure
CodeTools:-Test(StokesWaves(),
[eta(t,x) =
2^(1/2)*`G__2,2`^(1/2)*cos(theta(t__0,t__1,t__2,x))*epsilon+(1/2*`F__3,2`*2^(1/2)/`G__2,2`^(1/2)*sin(theta(t__0,t__1,t__2,x))+1/2*`G__3,2`*2^(1/2)/`G__2,2`^(1/2)*cos(theta(t__0,t__1,t__2,x))+`G__2,2`*cos(2*theta(t__0,t__1,t__2,x)))*epsilon^2+(-`B__3,1`*sin(theta(t__0,t__1,t__2,x))+`F__3,2`*sin(2*theta(t__0,t__1,t__2,x))+`G__3,1`*cos(theta(t__0,t__1,t__2,x))+`G__3,2`*cos(2*theta(t__0,t__1,t__2,x))+3/4*`G__2,2`^(3/2)*2^(1/2)*cos(3*theta(t__0,t__1,t__2,x)))*epsilon^3,
phi(t,x,z) =
exp(z)*2^(1/2)*`G__2,2`^(1/2)*sin(theta(t__0,t__1,t__2,x))*epsilon+(1/2*exp(z)*`G__3,2`*2^(1/2)/`G__2,2`^(1/2)*sin(theta(t__0,t__1,t__2,x))-1/2*exp(z)*`F__3,2`*2^(1/2)/`G__2,2`^(1/2)*cos(theta(t__0,t__1,t__2,x)))*epsilon^2+(exp(z)*(-1/4*`G__2,2`^(3/2)*2^(1/2)+`G__3,1`)*sin(theta(t__0,t__1,t__2,x))+exp(z)*`B__3,1`*cos(theta(t__0,t__1,t__2,x)))*epsilon^3,
theta(t__0,t__1,t__2,x) = -`G__2,2`*t__2+_C1-t__0+x],
label="Default StokesWaves Procedure Test"):

# Test 2nd-order StokesWaves procedure
CodeTools:-Test(StokesWaves(2),
[eta(t,x) =
2^(1/2)*`G__2,2`^(1/2)*cos(theta(t__0,t__1,x))*epsilon+(-`B__2,1`*sin(theta(t__0,t__1,x))+`A__2,1`*cos(theta(t__0,t__1,x))+`G__2,2`*cos(2*theta(t__0,t__1,x)))*epsilon^2,
phi(t,x,z) =
exp(z)*2^(1/2)*`G__2,2`^(1/2)*sin(theta(t__0,t__1,x))*epsilon+(exp(z)*`A__2,1`*sin(theta(t__0,t__1,x))+exp(z)*`B__2,1`*cos(theta(t__0,t__1,x)))*epsilon^2,
theta(t__0,t__1,x) = x-t__0+_C1],
label="2nd-Order StokesWaves Procedure Test"):

end proc:

StokesWaves := proc(
  e_order::integer:=3, # highest order in epsilon to keep (leading order is e_order 1)
  leading_order::integer:=1, # Leading order of perturbation expansion for dependent variable
  t_num::integer:=e_order-leading_order, # number of time scales to implement
  bot_depth::name:=-infinity, # z-coordinate, measured from z=0 at surface (+z upwards) of the bottom; can be +/-infinity
  pres_forcing::truefalse:=false,  # if true, apply pressure forcing to the surface as P(theta) = e*p*eta(theta + psi__p); if false, set P(theta) = 0. Here, theta=x-c__0*t[0]-c__1*t[1]-...
  $)
local
  eta__0,
  ts,
  tsZero,
  IndDefs,
  DepDefs,
  INCOMP,
  BOT_BC,
  KIN_BC,
  DYN_BC,
  PDEs,
  Dep_Expansion,
  Indep_Expansion,
  pdes,
  assumptions,
  trial_functions,
  multiplier,
  j,
  orth_basis,
  ICs,
  const,
  exclude_vars,
  sols,
  gen_sol,
  exclude_sol:

# Load packages
read("MultipleScales.mpl"):


# Since P is proportional to e*Eta, p__n will be defined in terms of
# eta__(n-1); therefore, we need eta__0 to be defined
unassign('j'):
eta__0 := unapply(0, seq(cat(t__,j),j=0..t_num),x):

# Define our system of equations
INCOMP := diff(phi(t,x,z),x,x) + diff(phi(t,x,z),z,z) = 0:
BOT_BC := eval(diff(phi(t,x,z),z),z=bot_depth) = 0:
KIN_BC := diff(eta(t,x),t) + diff(eta(t,x),x)*diff(phi(t,x,z),x) -
  diff(phi(t,x,z),z):
DYN_BC := P(t,x) + eta(t,x) + diff(phi(t,x,z),t) +
  1/2*(diff(phi(t,x,z),x)^2 + diff(phi(t,x,z),z)^2):

# Define form of pressure forcing
if not pres_forcing then
  DYN_BC := eval(DYN_BC, P=0):
end if:

# Evaluate at the surface
KIN_BC := eval(convert(taylor(KIN_BC,z=0,e_order+1),polynom),z=eta(t,x))=0:
DYN_BC := eval(convert(taylor(DYN_BC,z=0,e_order+1),polynom),z=eta(t,x))=0:

PDEs := [INCOMP, BOT_BC, KIN_BC, DYN_BC]:

# Generate order-by-order expansion of equations
pdes, IndDefs, DepDefs := MultipleScales:-GenEqns(PDEs, epsilon, e_order, {t},
  ':-leading_order'=leading_order):
ts := op(MultipleScales:-IndName(IndDefs)):

# Create assumptions (c__0 will have solutions {-1,1})
unassign('i'):
assumptions := {`F__1,1` = 0, `G__1,1` <> 0,
  theta(ts,x) <> 0, diff(theta(ts,x),x) = 1, diff(theta(ts,x),t__0) = -1}:

# Define trial functions
unassign('l', 'multiplier'):
trial_functions := {}:
multiplier:=0:
for j from leading_order to e_order do
  multiplier := multiplier + 1: 
  if bot_depth <> -infinity then
    add(cosh(l*(z-bot_depth))*cat(`A__`,j,`,`,l)*
      sin(l*theta(ts,x)), l=1..multiplier) +
    add(cosh(l*(z-bot_depth))*cat(`B__`,j,`,`,l)*
      cos(l*theta(ts,x)), l=1..multiplier):
  else
    add(exp(l*z)*cat(`A__`,j,`,`,l)*sin(l*theta(ts,x)),
      l=1..multiplier)+
    add(exp(l*z)*cat(`B__`,j,`,`,l)*cos(l*theta(ts,x)),
      l=1..multiplier):
  end if:
  convert(%,expsincos):
  trial_functions := trial_functions union {cat(phi__,j)(ts,x,z) = %}:

  add(cat(`F__`,j,`,`,l)*sin(l*theta(ts,x)), l=1..multiplier)+
    add(cat(`G__`,j,`,`,l)*cos(l*theta(ts,x)), l=1..multiplier):
  convert(%,expsincos):
  trial_functions := trial_functions union {cat(eta__,j)(ts,x) = %}:
end do:

orth_basis := {}:
multiplier:=0:
# Generate orthogonal basis
for j from leading_order to e_order do
  multiplier := multiplier + 1: 
  orth_basis := orth_basis union
    {seq(cos(l*theta(ts,x)),l=1..multiplier),
     seq(sin(l*theta(ts,x)),l=1..multiplier)}:
end do:

# Generate initial conditions
tsZero := seq(0,j=0..t_num):
ICs := {}:

# Specify constants (including leading amplitude)
const := {p, psi__p, A, ts, x}:
exclude_vars := {theta(ts,x)}:

sols := MultipleScales:-SolveSystem(pdes, trial_functions,
  orth_basis, const, ':-exclude_vars'=exclude_vars,
  ':-assumptions'=assumptions, ':-ICs'=ICs):

# Recreate dependent variables
map((x,arg) -> x = eval(x,arg), {eta(t,x), phi(t,x,z)}, DepDefs);

# Combine solutions
gen_sol, exclude_sol := MultipleScales:-CombineSolutions(%, sols,
'exclude_vars'=exclude_vars):

### Remove homogenous terms from Eta
#indets(map(rhs,gen_sol), 'assignable'):
#% minus const minus {e, ts, x, z, t, theta(ts,x)}:
#map(x -> x = 0, %):
#assign(%):

# Re-add time dependence to exclude_sol (gen_sol should already have it)
exclude_sol := eval(exclude_sol, MultipleScales:-IndNameToFunc(IndDefs)):

# Package solutions together
sols := [op(gen_sol), op(exclude_sol)]:

# Re-insert time dependence to ts
sols := MultipleScales:-EvalSolutions(sols,
MultipleScales:-IndFuncToName(IndDefs), MultipleScales:-IndFunc(IndDefs)):

# Verify solution
MultipleScales:-VerifySolution(PDEs, e_order, [op(sols),
op(IndDefs)]):

# Undefine t-dependence (so t[j] are just variables, not functions of
# t); this makes the output look nicer
#eval['recurse'](sols, IndDefs):
eval['recurse'](sols, MultipleScales:-IndFuncToName(IndDefs)):

return %:

end proc:

end module:

interface(ansi=true, errorbreak=2):

StokesWaves:-StokesWaves(2);
