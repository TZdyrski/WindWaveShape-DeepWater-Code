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
[y(t) =
a*cos(tau(t__0,t__1))+(-1/32*nu*a^3*cos(tau(t__0,t__1))+1/32*nu*a^3*cos(3*tau(t__0,t__1)))*epsilon,
tau(t__0,t__1) = t__0+3/8*nu*a^2*
t__1],
label="1st-Order Duffing Procedure Test"):

# Test 2nd-order Duffing procedure
CodeTools:-Test(Duffing(2),
[y(t) =
a*cos(tau(t__0,t__1,t__2))+(-1/32*nu*a^3*cos(tau(t__0,t__1,t__2))+1/32*nu*a^3*cos(3*tau(t__0,t__1,t__2)))*epsilon+(23/1024*nu^2*a^5*cos
(tau(t__0,t__1,t__2))-3/128*nu^2*a^5*cos(3*tau(t__0,t__1,t__2))+1/1024*nu^2*a^5*cos(5*tau(t__0,t__1,t__2)))*epsilon^2,
tau(t__0,t__1,t__2) =
t__0+3/8*a^2*nu*t__1-21/256*a^4*nu^2*t__2],
label="2nd-Order Duffing Procedure Test"):

# Test 3rd-order Duffing procedure
CodeTools:-Test(Duffing(3),
[y(t) =
a*cos(tau(t__0,t__1,t__2,t__3))+(-1/32*cos(tau(t__0,t__1,t__2,t__3))*a^3*nu+1/32*a^3*nu*cos(3*tau(t__0,t__1,t__2,t__3)))*epsilon+(-3/
128*a^5*nu^2*cos(3*tau(t__0,t__1,t__2,t__3))+1/1024*a^5*nu^2*cos(5*tau(t__0,t__1,t__2,t__3))+23/1024*a^5*nu^2*cos(tau(t__0,t__1,t__2,t__3)))*
epsilon^2+(-3/2048*a^7*nu^3*cos(5*tau(t__0,t__1,t__2,t__3))+1/32768*a^7*nu^3*cos(7*tau(t__0,t__1,t__2,t__3))+297/16384*a^7*nu^3*cos(3*tau(t__0,
t__1,t__2,t__3))-547/32768*a^7*nu^3*cos(tau(t__0,t__1,t__2,t__3)))*epsilon^3,
tau(t__0,t__1,t__2,t__3) = t__0+3/8*nu*a^2*t__1+81/2048*a^6*nu^3*
t__3-21/256*a^4*nu^2*t__2],
label="3rd-Order Duffing Procedure Test"):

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
const := {nu}:

assumptions := {nu::positive}:

# Generate initial conditions
ICs := {y(0) = 1, D(y)(0)=0}:

# Solve equations
MultipleScales:-CompleteSystem(PDEs, e_order,
  ':-scales'=t, ':-const'=const, 'constraints'=constraints, 'ICs'=ICs,
  ':-assumptions'=assumptions, ':-restrict_scales'=true):

return %:

end proc:

end module:

Duffing:-Duffing(1):
combine(%, trig);
