#!/home/tzdyrski/bin/maple -q
#
# Solves the Duffing oscillator using the method of multiple scales.
#
# Written for Maple 2018
# Thomas Zdyrski (tzdyrski@ucsd.edu)
# 19 March 2018

restart():

Duffing := module()

export
  UnitTests,
  Duffing:

UnitTests := proc()

description "Run unit tests.":

# Test 1st-order Duffing procedure
CodeTools:-Test(Duffing(1),
{[y(t) =
a*cos(t__0+3/8*a^2*nu*t__1)+(-1/32*cos(t__0)*nu*a^3+1/32*nu*a^3*cos(9/8*a^2*nu*t__1+3*t__0))*epsilon]},
label="1st-Order Duffing Procedure Test"):

end proc:

Duffing := proc(
  e_order::integer:=1, # highest order in epsilon to keep (leading order is e_order 1)
  {leading_order_eqs::integer:=0, # Leading order of perturbation expansion for dependent variable
   t_num::integer:=e_order-leading_order_eqs+1}, # number of time scales to implement
  $)
local
  PDEs,
  ts,
  constraints,
  ICs,
  const,
  assumptions:

# Load packages
read("MultipleScales.mpl"):

interface(ansi=true, errorbreak=2):

# Define our system of equations
PDEs := {diff(y(t),t,t) + y(t) + epsilon*nu*y(t)^3 = 0}:

# Generate time scales
ts := op(MultipleScales:-IndName(
  MultipleScales:-IndGen(t, t_num))):

# Create constraints
constraints := {y__0(ts) <> 0}:

# Specify constants (including leading amplitude)
const := {nu, a}:

assumptions := {nu::positive}:

# Generate initial conditions
ICs := {y(0) = a, D(y)(0)=0}:

# Solve equations
MultipleScales:-CompleteSystem(PDEs, e_order,
  ':-scales'=t, ':-const'=const, 'constraints'=constraints, 'ICs'=ICs,
  ':-assumptions'=assumptions, ':-restrict_scales'=true):

return %:

end proc:

end module:

#Duffing:-Duffing(2);
#lprint(%):
#combine(%, trig);
