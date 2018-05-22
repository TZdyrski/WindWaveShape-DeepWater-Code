#!/home/tzdyrski/bin/maple -q
#
# Solves the Duffing oscillator using the method of multiple scales.
#
# Written for Maple 2018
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
   t_num::integer:=e_order-leading_order_eqs+1, # number of time scales to implement
   MMS::truefalse:=false}, # if true (default: false), use the method of
                           # multiple scales instead of the Poincare-Lindstedt method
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
  assumptions,
  constantsToReplace:

# Load packages
read("MultipleScales.mpl"):

interface(ansi=true, errorbreak=2):

# Define our system of equations
PDEs := {diff(y(t),t,t) + y(t) + epsilon*nu*y(t)^3 = 0}:

# Generate time scales
ts := op(MultipleScales:-IndName(
  MultipleScales:-IndGen(t, t_num))):

# Create constraints
constraints := {`C__0,1` <> 0, `S__0,1` = 0, D[1](tau)(ts) = 1}:

# Define trial functions
unassign('l','multiplier'):
trial_functions := {}:
multiplier:=-1:
for j from leading_order_eqs to e_order do
  multiplier := multiplier + 2:
  add(cat(`C__`,j,`,`,l)*cos(l*tau(ts)),l=1..multiplier)+
  add(cat(`S__`,j,`,`,l)*sin(l*tau(ts)),l=1..multiplier):
  convert(%,expsincos):
  trial_functions := trial_functions union {cat(y__,j)(ts) = %}:
end do:

orth_basis := {}:
multiplier:=-1:
# Generate orthogonal basis
for j from leading_order_eqs to e_order do
  multiplier := multiplier + 2:
  orth_basis := orth_basis union
    {seq(cos(j*tau(ts)),j=1..multiplier),
     seq(sin(j*tau(ts)),j=1..multiplier)}:
end do:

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

# Add IC for tau
ICs := ICs union {tau(tsZero) = 0}:

# Specify constants (including leading amplitude)
const := {nu,a}:
exclude_vars := {tau(ts)}:

assumptions := {a::positive, nu::positive}:

# Change from Poincare-Lindstedt to method of multiple scales (except
# for leading order, as they are equivalent)
if MMS and e_order-leading_order_eqs > 0 then
  # Determine all constants
  constantsToReplace := indets(trial_functions, 'assignable'(name)) minus
    const minus {ts}:
  # Replace constants with slow-time-dependent functions
  trial_functions := subsindets(trial_functions, {map(identical,
    constantsToReplace)}, x -> x(ts[2])):
  constraints := subsindets(constraints, {map(identical,
    constantsToReplace)}, x -> x(ts[2])):

  # For method of multiple scales, we cannot apply ICs to highest order
  # solution
  ICs := remove((x,y) -> has(lhs(x),y), ICs, cat(y__,e_order)):
end if:

# Solve equations
MultipleScales:-CompleteSystem(PDEs, e_order,
  trial_functions, orth_basis, ':-scales'=t,
  ':-leading_order_eqs'=leading_order_eqs, ':-const'=const,
  'constraints'=constraints, 'exclude_vars'=exclude_vars, 'ICs'=ICs,
  ':-assumptions'=assumptions):

return %:

end proc:

end module:

Duffing:-Duffing(2);
