#!/home/tzdyrski/bin/maple -q
#
# Solves the Duffing oscillator using the method of multiple scales.
#
# Written for Maple 2017
# Thomas Zdyrski (tzdyrski@ucsd.edu)
# 19 March 2018

Duffing := module()

export
  UnitTests,
  Duffing:

UnitTests := proc()

description "Run unit tests.":

# Test 1st-order Duffing procedure
CodeTools:-Test(Duffing(1),
[Y(t) =
a*cos(theta(t__0,t__1))+(-1/32*nu*a^3*cos(theta(t__0,t__1))+1/32*nu*a^3*cos(3*theta(t__0,t__1)))*epsilon,
theta(t__0,t__1) = t__0+3/8*nu*a^2*
t__1],
label="1st-Order Duffing Procedure Test"):

# Test 2nd-order Duffing procedure
CodeTools:-Test(Duffing(2),
[Y(t) =
a*cos(theta(t__0,t__1,t__2))+(-1/32*nu*a^3*cos(theta(t__0,t__1,t__2))+1/32*nu*a^3*cos(3*theta(t__0,t__1,t__2)))*epsilon+(23/1024*nu^2*a^5*cos
(theta(t__0,t__1,t__2))-3/128*nu^2*a^5*cos(3*theta(t__0,t__1,t__2))+1/1024*nu^2*a^5*cos(5*theta(t__0,t__1,t__2)))*epsilon^2,
theta(t__0,t__1,t__2) =
t__0+3/8*a^2*nu*t__1-21/256*a^4*nu^2*t__2],
label="2nd-Order Duffing Procedure Test"):

end proc:

Duffing := proc(
  e_order::integer:=1, # highest order in epsilon to keep (leading order is e_order 1)
  leading_order::integer:=0, # Leading order of perturbation expansion for dependent variable
  t_num::integer:=e_order-leading_order, # number of time scales to implement
  $)
local
  ts__t,
  ts,
  ts__t_to_ts,
  ts_to_ts__t,
  PDEs,
  Dep_Expansion,
  Indep_Expansion,
  pdes,
  assumptions,
  trial_functions,
  multiplier,
  j,
  orth_basis,
  tsZero,
  ICs,
  l,
  const,
  exclude_vars,
  sols,
  gen_sol,
  exclude_sol:

# Load packages
read("MultipleScales.mpl"):

interface(ansi=true, errorbreak=2):

# Define group of time scales dependent on t
ts__t := seq(cat(t__,j)(t),j=0..t_num):
ts := seq(cat(t__,j),j=0..t_num):
ts__t_to_ts := {seq(cat(t__,j)(t) =cat(t__,j),j=0..t_num)}:
ts_to_ts__t := {seq(cat(t__,j)(t)=epsilon^j*t,j=0..t_num)}:

# Define our system of equations
PDEs := {diff(Y(t),t,t) + Y(t) + epsilon*nu*Y(t)^3 = 0}:

unassign('j'):
# Define dependent variables in a perturbation series
Dep_Expansion := {Y = unapply(add(cat(y__,j)(ts__t)*epsilon^j,
  j=leading_order..e_order),t)}:

# Define t-dependence of t[j]
Indep_Expansion := {seq(diff(cat(t__,j)(t),t) = epsilon^j, j=0..t_num)}:

# Make substitutions
eval['recurse'](PDEs, Indep_Expansion union Dep_Expansion):

# Undefine t-dependence (so t[j] are just variables, not functions of
# t); this makes solving the systems easier
eval['recurse'](%, ts__t_to_ts):

# Remove terms above order $e_order$
map2(map,MultipleScales:-TruncateExpr,%,e_order):

# Collect terms order-by-order
unassign('j'):
pdes := map[5](map2, map, coeff, %, epsilon, [seq(j,j=leading_order..e_order)]):

# Create assumptions
assumptions := {`R__0,1` <> 0, `S__0,1` = 0, D[1](theta)(ts) = 1}:

# Define trial functions
unassign('l','multiplier'):
trial_functions := {}:
multiplier:=-1:
for j from leading_order to e_order do
  multiplier := multiplier + 2: 
  add(cat(`R__`,j,`,`,l)*cos(l*theta(ts)),l=1..multiplier)+
  add(cat(`S__`,j,`,`,l)*sin(l*theta(ts)),l=1..multiplier):
  convert(%,expsincos):
  trial_functions := trial_functions union {cat(y__,j)(ts) = %}:
end do:

orth_basis := {}:
multiplier:=-1:
# Generate orthogonal basis
for j from leading_order to e_order do
  multiplier := multiplier + 2: 
  orth_basis := orth_basis union
    {seq(cos(j*theta(ts)),j=1..multiplier),
     seq(sin(j*theta(ts)),j=1..multiplier)}:
end do:

# Generate initial conditions
tsZero := seq(0,j=0..t_num):
ICs := {}:
for j from leading_order to e_order do
  # Initial position
  ICs := ICs union {cat(y__,j)(tsZero) = 0}:
  # Initial velocities (with respect to each timescale)
  for l from 0 to t_num do
    ICs := ICs union {D[l+1](cat(y__,j))(tsZero)=0}:
  end do:
end do:
# Change leading order IC
ICs := ICs minus {cat(y__,leading_order)(tsZero)=0} union
  {cat(y__,leading_order)(tsZero) = a}:

const := {nu,a, ts}:
exclude_vars := {theta(ts)}:

sols := MultipleScales:-SolveSystem(pdes, trial_functions,
  orth_basis, const, 'assumptions'=assumptions,
  'exclude_vars'=exclude_vars, 'ICs'=ICs):

# Simplifiy solutions
sols := map(simplify, sols) assuming a>0, nu>0:
sols := map(combine, sols, 'trig'):

# Recreate dependent variables
map((x,arg) -> x = eval(x,arg), {Y(t)}, Dep_Expansion);

# Combine solutions
gen_sol, exclude_sol := MultipleScales:-CombineSolutions(%, sols,
'exclude_vars'=exclude_vars):

# Re-add time dependence to exclude_sol (gen_sol should already have it)
exclude_sol := eval(exclude_sol, {seq(cat(t__,j) =cat(t__,j)(t),j=0..t_num)}):

# Package solutions together
sols := [op(gen_sol), op(exclude_sol)]:

# Re-insert time dependence to ts
sols := MultipleScales:-EvalSolutions(sols, ts_to_ts__t, {ts__t}):

# Verify solution
MultipleScales:-VerifySolution(PDEs, e_order, [op(sols), op(ts_to_ts__t)]):

# Undefine t-dependence (so t[j] are just variables, not functions of
# t); this makes the output look nicer
eval['recurse'](sols, ts__t_to_ts):

return %:

end proc:

end module:

Duffing:-Duffing(2);
