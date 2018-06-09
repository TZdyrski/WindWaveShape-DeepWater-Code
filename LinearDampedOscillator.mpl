#!/home/tzdyrski/bin/maple -q
#
# Solves the Linear damped oscillator using the method of multiple scales.
#
# Written for Maple 2017
# Thomas Zdyrski (tzdyrski@ucsd.edu)
# 10 April 2018

restart():

LinDamped := module()

export
  UnitTests,
  LinDamped:

UnitTests := proc()

description "Run unit tests.":

end proc:

LinDamped := proc(
  e_order::integer:=1, # highest order in epsilon to keep (leading order is e_order 1)
  {leading_order_eqs::integer:=0, # Leading order of perturbation expansion for dependent variable
   t_num::integer:=e_order-leading_order_eqs+1, # number of time scales to implement
   MMS::truefalse:=false}, # if true (default: false), use the method of
                           # multiple scales instead of the Poincare-Lindstedt method
  $)
local
  PDEs,
  ts,
  constraints,
  multiplier,
  j,
  tsZero,
  ICs,
  l,
  const,
  exclude_vars,
  assumptions,
  constantsToReplace:

# Load packages
read("MultipleScales.mpl"):

interface(ansi=true, errorbreak=2):

# Define our system of equations
PDEs := {diff(y(t),t,t) + (1+epsilon)*y(t) + 2*epsilon*diff(y(t),t) = 0}:

# Generate time scales
ts := op(MultipleScales:-IndName(
  MultipleScales:-IndGen(t, t_num))):

# Create constraints
constraints := {}:

# Generate initial conditions
tsZero := seq(0,j=0..t_num-1):
ICs := {}:
for j from leading_order_eqs to e_order do
  # Initial position
  ICs := ICs union {cat(y__,j)(tsZero) = 0}:
  # Initial velocities (with respect to t__0)
  ICs := ICs union {D[1](cat(y__,j))(tsZero)=0}:
end do:
# Change leading order IC
ICs := ICs minus {cat(y__,leading_order_eqs)(tsZero)=0} union
  {cat(y__,leading_order_eqs)(tsZero) = a}:

const := {nu,a}:
exclude_vars := {tau(ts)}:

assumptions := {a::positive, nu::positive}:

# Change from Poincare-Lindstedt to method of multiple scales (except
# for leading order, as they are equivalent)
if MMS and e_order-leading_order_eqs > 0 then
  # For method of multiple scales, we cannot apply ICs to highest order
  # solution
  ICs := remove((x,y) -> has(lhs(x),y), ICs, cat(y__,e_order)):
end if:
ICs := {y(0) = 1, D(y)(0)=0}:

# Solve equations
MultipleScales:-CompleteSystem(PDEs, e_order,
  ':-scales'=t,
  ':-leading_order_eqs'=leading_order_eqs, ':-const'=const,
  'constraints'=constraints, 'exclude_vars'=exclude_vars, 'ICs'=ICs,
  ':-assumptions'=assumptions, ':-restrict_scales'=true):

return %:

end proc:

end module:

LinDamped:-LinDamped(2):
combine(%, trig);
