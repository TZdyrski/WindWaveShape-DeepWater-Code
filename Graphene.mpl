#!/home/tzdyrski/bin/maple -q
#
# Solves the Van der Pol oscillator using the method of multiple scales.
#
# Written for Maple 2018
# Thomas Zdyrski (tzdyrski@ucsd.edu)
# 14 April 2018

Graphene := module()

export
  UnitTests,
  Graphene:

UnitTests := proc()

description "Run unit tests.":

end proc:

Graphene := proc(
  e_order::integer:=1, # highest order in epsilon to keep (leading order is e_order 1)
  {leading_order_eqs::integer:=1, # Leading order of perturbation expansion for dependent variable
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
  ind_vars,
  assumptions,
  constantsToReplace,
  unit,
  pdes,
  IndDefs,
  DepDefs,
  new_ind_vars:

# Load packages
read("MultipleScales.mpl"):

interface(ansi=true, errorbreak=2):

# Define our system of equations
PDEs := [
diff(Gamma(t,x)*n(t,x),t) + diff(Gamma(t,x)*n(t,x)*u(t,x),x) = 0,
diff(Gamma(t,x)*(e(t,x)+P(t,x)),t) +
  diff(Gamma(t,x)*(e(t,x)+P(t,x))*u(t,x),x) - diff(P(t,x),t) =
  Gamma(t,x)*n(t,x)*ee*E(t,x)*u(t,x),
Gamma(t,x)^2*(e(t,x)+P(t,x))*(diff(u(t,x),t) + u(t,x)*diff(u(t,x),x)) =
  -(u(t,x)*diff(P(t,x),t) + diff(P(t,x),x)) + n(t,x)*ee*(E(t,x) +
  u(t,x)*B(t,x))
]:
PDEs := eval(PDEs,
  {Gamma = ((t,x) -> 1+u(t,x)^2),
  B=0, E=((t,x) -> A/ee*(diff(n(t,x),x) +
  epsilon*d1*d2*diff(n(t,x),x,x,x)))}):

# A:=4*Pi*ee^2*d1*d2/kappa/(d1+d2):

# Dirac fluid
#PDEs := eval(PDEs, {e = ((t,x) -> d*P(t,x))}):

ind_vars := {x}:

pdes, IndDefs, DepDefs, new_ind_vars := MultipleScales:-GenEqns(PDEs,
  e_order, ':-scales'=t, ':-scales_order'=t_num,
  ':-leading_order_eqs'=leading_order_eqs, ':-ind_vars'=ind_vars)[1..4]:

return pdes:

# Generate time scales
ts := op(MultipleScales:-IndName(
  MultipleScales:-IndGen(t, t_num))):

# Create constraints
constraints := {`PC__1,1` <> 0, `PS__1,1` = 0}:

# Define trial functions
unassign('l','multiplier'):
trial_functions := {}:
multiplier:=0:
for j from leading_order_eqs to e_order do
  multiplier := multiplier + 1:

  cat(`Pcons__`,j)+
  add(cat(`PC__`,j,`,`,l)*cos(l*(x+tau(ts))),l=1..multiplier)+
  add(cat(`PS__`,j,`,`,l)*sin(l*(x+tau(ts))),l=1..multiplier):
  convert(%,expsincos):
  trial_functions := trial_functions union {cat(P__,j)(ts,x) = %}:

  cat(`ucons__`,j)+
  add(cat(`uC__`,j,`,`,l)*cos(l*(x+tau(ts))),l=1..multiplier)+
  add(cat(`uS__`,j,`,`,l)*sin(l*(x+tau(ts))),l=1..multiplier):
  convert(%,expsincos):
  trial_functions := trial_functions union {cat(u__,j)(ts,x) = %}:

  cat(`ncons__`,j)+
  add(cat(`nC__`,j,`,`,l)*cos(l*(x+tau(ts))),l=1..multiplier)+
  add(cat(`nS__`,j,`,`,l)*sin(l*(x+tau(ts))),l=1..multiplier):
  convert(%,expsincos):
  trial_functions := trial_functions union {cat(n__,j)(ts,x) = %}:
end do:
trial_functions := remove((x,y) -> member(lhs(x),y), trial_functions,
  {P__0(ts,x),u__0(ts,x),n__0(ts,x)}):
trial_functions := trial_functions union {P__0(ts,x) = P0, u__0(ts,x)=0,
  n__0(ts,x) = n0}:

orth_basis := {}:
multiplier:=0:
# Generate orthogonal basis
for j from leading_order_eqs to e_order do
  multiplier := multiplier + 1:
  orth_basis := orth_basis union
    {seq(cos(j*tau(ts)),j=1..multiplier),
     seq(sin(j*tau(ts)),j=1..multiplier)}:
end do:
# Add constant
unit := t -> 1:
orth_basis := orth_basis union {'unit'(tau(ts))}:

# Generate initial conditions
tsZero := seq(0,j=0..t_num-1):
ICs := {}:
for j from leading_order_eqs to e_order do
  # Initial velocities (with respect to t__0)
  ICs := ICs union {D[1](cat(y__,j))(tsZero)=0}:
end do:
# Change leading order IC
ICs := ICs minus {cat(y__,leading_order_eqs)(tsZero)=0}:
# The Graphene oscillator has a unique limit cycle; since
# Poincare-Lindstedt can only find the limit cycles, we won't specify
# the initial position, y__0(tsZero)
ICs := {}:

const := {d, d1, d2, ee, P0, n0, kappa}:
exclude_vars := {tau(ts)}:
ind_vars := {x}:

assumptions := {}:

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
  'constraints'=constraints, ':-ind_vars'=ind_vars,
  'exclude_vars'=exclude_vars, 'ICs'=ICs, ':-assumptions'=assumptions,
  'extract_type'="innerProduct",
  'scales_order'=t_num):

return %:

end proc:

end module:

Graphene:-Graphene(2, 't_num'=2);
