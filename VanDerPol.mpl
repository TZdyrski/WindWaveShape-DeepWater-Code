#!/home/tzdyrski/bin/maple -q
#
# Solves the Van der Pol oscillator using the method of multiple scales.
#
# Written for Maple 2018
# Thomas Zdyrski (tzdyrski@ucsd.edu)
# 20 March 2018

VanDerPol := module()

export
  UnitTests,
  VanDerPol:

UnitTests := proc()

description "Run unit tests.":

# Test default VanDerPol procedure
CodeTools:-Test(VanDerPol(),
[y(t) =
-2*cos(tau(t__0,t__1))+(`C__1,1`*cos(tau(t__0,t__1))-3/4*nu*sin(tau(t__0,t__1))+1/4*nu*sin(3*tau(t__0,t__1)))*epsilon,
tau(t__0,t__1) = t__0],
label="Default VanDerPol Procedure Test"):

# Test 3rd-order VanDerPol procedure
CodeTools:-Test(VanDerPol(3),
[y(t) =
-2*cos(tau(t__0,t__1,t__2,t__3))+(-3/4*nu*sin(tau(t__0,t__1,t__2,t__3))+1/4*nu*sin(3*tau(t__0,t__1,t__2,t__3)))*epsilon+(1/8*nu^2*cos(tau(t__0,t__1,t__2,t__3))-3/16*cos(3*tau(t__0,t__1,t__2,t__3))*nu^2+5/96*nu^2*cos(5*tau(t__0,t__1,t__2,t__3)))*epsilon^2+(`C__3,1`*cos(tau(t__0,t__1,t__2,t__3))+7/256*nu^3*sin(tau(t__0,t__1,t__2,t__3))-21/256*nu^3*sin(3*tau(t__0,t__1,t__2,t__3))+35/576*nu^3*sin(5*tau(t__0,t__1,t__2,t__3))-7/576*nu^3*sin(7*tau(t__0,t__1,t__2,t__3)))*epsilon^3,
tau(t__0,t__1,t__2,t__3) = t__0-1/16*nu^2*t__2],
label="3rd-Order VanDerPol Procedure Test"):

# Test 5th-order VanDerPol procedure

CodeTools:-Test(VanDerPol(5),
[y(t) =
-2*cos(tau(t__0,t__1,t__2,t__3,t__4,t__5))+(-3/4*nu*sin(tau(t__0,t__1,t__2,t__3,t__4,t__5))+1/4*nu*sin(3*tau(t__0,t__1,t__2,t__3,t__4,t__5)))*epsilon+(1/8*nu^2*cos(tau(t__0,t__1,t__2,t__3,t__4,t__5))-3/16*cos(3*tau(t__0,t__1,t__2,t__3,t__4,t__5))*nu^2+5/96*nu^2*cos(5*tau(t__0,t__1,t__2,t__3,t__4,t__5)))*epsilon^2+(7/256*nu^3*sin(tau(t__0,t__1,t__2,t__3,t__4,t__5))-21/256*nu^3*sin(3*tau(t__0,t__1,t__2,t__3,t__4,t__5))+35/576*nu^3*sin(5*tau(t__0,t__1,t__2,t__3,t__4,t__5))-7/576*nu^3*sin(7*tau(t__0,t__1,t__2,t__3,t__4,t__5)))*epsilon^3+(-73/12288*nu^4*cos(tau(t__0,t__1,t__2,t__3,t__4,t__5))+47/1536*nu^4*cos(3*tau(t__0,t__1,t__2,t__3,t__4,t__5))-1085/27648*nu^4*cos(5*tau(t__0,t__1,t__2,t__3,t__4,t__5))+2149/110592*nu^4*cos(7*tau(t__0,t__1,t__2,t__3,t__4,t__5))-61/20480*nu^4*cos(9*tau(t__0,t__1,t__2,t__3,t__4,t__5)))*epsilon^4+(`C__5,1`*cos(tau(t__0,t__1,t__2,t__3,t__4,t__5))+12971/4423680*nu^5*sin(tau(t__0,t__1,t__2,t__3,t__4,t__5))+2591/294912*nu^5*sin(3*tau(t__0,t__1,t__2,t__3,t__4,t__5))-52885/2654208*nu^5*sin(5*tau(t__0,t__1,t__2,t__3,t__4,t__5))+110621/6635520*nu^5*sin(7*tau(t__0,t__1,t__2,t__3,t__4,t__5))-7457/1228800*nu^5*sin(9*tau(t__0,t__1,t__2,t__3,t__4,t__5))+5533/7372800*nu^5*sin(11*tau(t__0,t__1,t__2,t__3,t__4,t__5)))*epsilon^5,
tau(t__0,t__1,t__2,t__3,t__4,t__5) =
t__0-1/16*nu^2*t__2+17/3072*nu^4*t__4],
label="5th-Order VanDerPol Procedure Test"):

end proc:

VanDerPol := proc(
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
PDEs := {diff(y(t),t,t) -epsilon*nu*(1-y(t)^2)*diff(y(t),t)+ y(t) = 0}:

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
  # Initial velocities (with respect to t__0)
  ICs := ICs union {D[1](cat(y__,j))(tsZero)=0}:
end do:
# Change leading order IC
ICs := ICs minus {cat(y__,leading_order_eqs)(tsZero)=0}:
# The VanDerPol oscillator has a unique limit cycle; since
# Poincare-Lindstedt can only find the limit cycles, we won't specify
# the initial position, y__0(tsZero)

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

VanDerPol:-VanDerPol(1);
