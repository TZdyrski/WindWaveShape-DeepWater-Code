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
[y(t) =
a*cos(theta(t__0,t__1))+(-1/32*nu*a^3*cos(theta(t__0,t__1))+1/32*nu*a^3*cos(3*theta(t__0,t__1)))*epsilon,
theta(t__0,t__1) = t__0+3/8*nu*a^2*
t__1],
label="1st-Order Duffing Procedure Test"):

# Test 2nd-order Duffing procedure
CodeTools:-Test(Duffing(2),
[y(t) =
a*cos(theta(t__0,t__1,t__2))+(-1/32*nu*a^3*cos(theta(t__0,t__1,t__2))+1/32*nu*a^3*cos(3*theta(t__0,t__1,t__2)))*epsilon+(23/1024*nu^2*a^5*cos
(theta(t__0,t__1,t__2))-3/128*nu^2*a^5*cos(3*theta(t__0,t__1,t__2))+1/1024*nu^2*a^5*cos(5*theta(t__0,t__1,t__2)))*epsilon^2,
theta(t__0,t__1,t__2) =
t__0+3/8*a^2*nu*t__1-21/256*a^4*nu^2*t__2],
label="2nd-Order Duffing Procedure Test"):

# Test 3rd-order Duffing procedure
CodeTools:-Test(Duffing(3),
[y(t) =
a*cos(theta(t__0,t__1,t__2,t__3))+(-1/32*cos(theta(t__0,t__1,t__2,t__3))*a^3*nu+1/32*a^3*nu*cos(3*theta(t__0,t__1,t__2,t__3)))*epsilon+(-3/
128*a^5*nu^2*cos(3*theta(t__0,t__1,t__2,t__3))+1/1024*a^5*nu^2*cos(5*theta(t__0,t__1,t__2,t__3))+23/1024*a^5*nu^2*cos(theta(t__0,t__1,t__2,t__3)))*
epsilon^2+(-3/2048*a^7*nu^3*cos(5*theta(t__0,t__1,t__2,t__3))+1/32768*a^7*nu^3*cos(7*theta(t__0,t__1,t__2,t__3))+297/16384*a^7*nu^3*cos(3*theta(t__0,
t__1,t__2,t__3))-547/32768*a^7*nu^3*cos(theta(t__0,t__1,t__2,t__3)))*epsilon^3,
theta(t__0,t__1,t__2,t__3) = t__0+3/8*nu*a^2*t__1+81/2048*a^6*nu^3*
t__3-21/256*a^4*nu^2*t__2],
label="3rd-Order Duffing Procedure Test"):

end proc:

Duffing := proc(
  e_order::integer:=1, # highest order in epsilon to keep (leading order is e_order 1)
  {leading_order::integer:=0, # Leading order of perturbation expansion for dependent variable
   t_num::integer:=e_order-leading_order}, # number of time scales to implement
  $)
local
  PDEs,
  ts,
  constraints,
  trial_functions,
  multiplier,
  j,
  orth_basis,
  tsZero,
  ICs,
  l,
  const,
  exclude_vars,
  assumptions:

# Load packages
read("MultipleScales.mpl"):

interface(ansi=true, errorbreak=2):

# Define our system of equations
PDEs := {diff(y(t),t,t) + y(t) + epsilon*nu*y(t)^3 = 0}:

# Generate time scales
ts := op(MultipleScales:-IndName(
  MultipleScales:-IndGen({t}, e_order-leading_order))):

# Create constraints
constraints := {`R__0,1` <> 0, `S__0,1` = 0, D[1](theta)(ts) = 1}:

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

assumptions := {a::positive, nu::positive}:

# Solve equations
MultipleScales:-CompleteSystem(PDEs, e_order,
  trial_functions, orth_basis, {t}, ':-leading_order'=leading_order,
  ':-const'=const, 'constraints'=constraints,
  'exclude_vars'=exclude_vars, 'ICs'=ICs,
 ':-assumptions'=assumptions):

return %:

end proc:

end module:

Duffing:-Duffing(2);
