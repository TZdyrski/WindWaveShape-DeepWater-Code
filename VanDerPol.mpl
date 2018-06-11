#!/home/tzdyrski/bin/maple -q
#
# Solves the Van der Pol oscillator using the method of multiple scales.
#
# Written for Maple 2018
# Thomas Zdyrski (tzdyrski@ucsd.edu)
# 20 March 2018

restart():

VanDerPol := module()

export
  UnitTests,
  VanDerPol:

UnitTests := proc()

description "Run unit tests.":

# Test default VanDerPol procedure
CodeTools:-Test(VanDerPol(),
{[y(t) =
2/(3*exp(-nu*t__1)+1)^(1/2)*cos(t__0)+(-9*sin(t__0)*(exp(-nu*t__1)*exp(nu*t__1)+3*exp(-nu*t__1))^(1/2)*exp(nu*t__1)*nu-27*sin(t__0)*(exp(-nu*t__1)*exp(nu*t__1)+3*exp(-nu*t__1))^(1/2)*nu-8*exp(nu*t__1)*nu*sin(3*t__0))/(32*(exp(-nu*t__1)*exp(nu*t__1)+3*exp(-nu*t__1))^(1/2)*exp(nu*t__1)+96*(exp(-nu*t__1)*exp(nu*t__1)+3*exp(-nu*t__1))^(1/2))*epsilon]},
label="Default VanDerPol Procedure Test"):

end proc:

VanDerPol := proc(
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
PDEs := {diff(y(t),t,t) -epsilon*nu*(1-y(t)^2)*diff(y(t),t)+ y(t) = 0}:

# Generate time scales
ts := op(MultipleScales:-IndName(
  MultipleScales:-IndGen(t, t_num))):

# Create constraints
constraints := {y__0(ts) <> 0}:

# Specify constants (including leading amplitude)
const := {nu}:

assumptions := {nu::positive}:

# Generate initial conditions
ICs := {y(0) = 1, D(y)(0)=0}:

# Solve equations
MultipleScales:-CompleteSystem(PDEs, e_order,
  ':-scales'=t, ':-leading_order_eqs'=leading_order_eqs,
  ':-const'=const, 'constraints'=constraints, 'ICs'=ICs,
  ':-assumptions'=assumptions, ':-restrict_scales'=true):

return %:

end proc:

end module:

#VanDerPol:-VanDerPol(1);
