#!/home/tzdyrski/bin/maple -q
#
# Solves the Stokes Wave problem using the method of multiple scales.
# Solves the irrotational Euler equations with a free surface.
#
# Written for Maple 2017
# Thomas Zdyrski (tzdyrski@ucsd.edu)
# 12 January 2018

# Clear environment
restart:

# Load packages
read("MultipleScales.mpl"):

interface(ansi=true, errorbreak=2):

# Set runtime parameters
e_order := 4: # highest order in epsilon to keep (leading order is
              # e_order 1)
leading_order := 1: # Leading order of perturbation expansion for
                   # dependent variable
t_num := e_order-leading_order: # number of time scales to implement
debugging := false:  # if true, turn debugging output on
bot_depth := -infinity: # z-coordinate, measured from z=0 at surface (+z
                        # upwards) of the bottom; can be -infinity
pres_forcing := false:  # if true, apply pressure forcing to the surface
                       # as P(theta) = e*p*eta(theta + psi__p); if
                       # false, set P(theta) = 0. Here,
                       # theta=x-c__0*t[0]-c__1*t[1]-...

# Define global order of expansions
Order := e_order+1:

# Define constants
# Note: this is a hack-y way of doing this: MAPLE doesn't recognize that
# bot_depth :: constant implies -bot_depth :: const. So, we extract all the
# indeterminants (in this case, variable names) from the expression for
# bot_depth
bot := op(indets(bot_depth)):
if bot <> NULL then
  # Finite depth
  assume(e > 0, psi__p::real, p>0, bot>0):
  constants := constants, bot, e, psi__p, p:
else
  # Infinite depth
  assume(e > 0, psi__p::real, p>0):
  constants := constants, e, psi__p, p:
end if:

# Hide tilde from variables with "assume" properties
interface(showassumed=0):

# Define form of pressure forcing
if not pres_forcing then P := 0 end if:
# Since P is proportional to e*Eta, p__n will be defined in terms of
# eta__(n-1); therefore, we need eta__0 to be defined
unassign('j'):
eta__0 := unapply(0, seq(cat(t__,j),j=0..t_num),x):

# Define group of time scales dependent on t
ts__t := seq(cat(t__,j)(t),j=0..t_num):

# Define aliases
alias(epsilon=e): # replace e with epsilon

# Define our system of equations
INCOMP := diff(Phi(t,x,z),x,x) + diff(Phi(t,x,z),z,z) = 0:
BOT_BC := diff(Phi(t,x,z),z) = 0:
KIN_BC := diff(Eta(t,x),t) + diff(Eta(t,x),x)*diff(Phi(t,x,z),x) -
  diff(Phi(t,x,z),z)=0:
DYN_BC := P(t,x) + Eta(t,x) + diff(Phi(t,x,z),t) +
  1/2*(diff(Phi(t,x,z),x)^2 + diff(Phi(t,x,z),z)^2)=0:

# Define dependent variables in a perturbation series
Phi := unapply(add(cat(phi__,j)(ts__t,x,z)*e^j, j=leading_order..e_order),t,x,z):
Eta := unapply(add(cat(eta__,j)(ts__t,x)*e^j, j=leading_order..e_order),t,x):
P := unapply(add(cat(p__,j)(ts__t,x)*e^j, j=leading_order..e_order),t,x):

# Define t-dependence of t[j]
KIN_BC := simplify(KIN_BC, {seq(diff(cat(t__,j)(t),t) = e^j,
  j=0..t_num)}):
DYN_BC := simplify(DYN_BC, {seq(diff(cat(t__,j)(t),t) = e^j,
  j=0..t_num)}):

# Taylor Expand
KIN_BC := convert(taylor(lhs(KIN_BC), z=0, e_order+1), polynom) = 0:
DYN_BC := convert(taylor(lhs(DYN_BC), z=0, e_order+1), polynom) = 0:

# Evaluate at surface
KIN_BC := eval(KIN_BC, z=Eta(t,x)):
DYN_BC := eval(DYN_BC, z=Eta(t,x)):

# Undefine t-dependence (so t[j] are just variables, not functions of
# t); this makes solving the systems easier
ts := seq(cat(t__,j),j=0..t_num):
tsLess := seq(cat(t__,j),j=1..t_num):
unassign(j):
KIN_BC := subs({seq(cat(t__,j)(t) = cat(t__,j),j=0..t_num)}, KIN_BC):
DYN_BC := subs({seq(cat(t__,j)(t) = cat(t__,j),j=0..t_num)}, DYN_BC):
Phi := unapply(add(cat(phi__,j)(ts,x,z)*e^j, j=leading_order..e_order),t,x,z):
Eta := unapply(add(cat(eta__,j)(ts,x)*e^j, j=leading_order..e_order),t,x):

# Change equations to Diff form
INCOMP := convert(INCOMP , Diff):
BOT_BC := convert(BOT_BC, Diff):
KIN_BC := convert(KIN_BC, Diff):
DYN_BC := convert(DYN_BC, Diff):

# Remove terms above order $e_order$
KIN_BC := MultipleScales:-TruncateExpr(lhs(KIN_BC),e_order) = 0:
DYN_BC := MultipleScales:-TruncateExpr(lhs(DYN_BC),e_order) = 0:

# Expand equations for coeff()
KIN_BC := expand(KIN_BC):
DYN_BC := expand(DYN_BC):

# Create assumptions (c__0 will have solutions {-1,1})
unassign('i'):
assumptions := {`F__1,1` = 0, `G__1,1` <> 0,
  theta(ts,x) <> 0, diff(theta(ts,x),x) = 1, diff(theta(ts,x),t__0) = -1}:

# Collect terms order-by-order
unassign('j'):
for j from leading_order to e_order do
  incomp[j] := coeff(lhs(INCOMP), e, j) = 0:
  bot_bc[j] := coeff(lhs(BOT_BC), e, j) = 0:
  kin_bc[j] := coeff(lhs(KIN_BC), e, j) = 0:
  dyn_bc[j] := coeff(lhs(DYN_BC), e, j) = 0:

  # Evaluate bot_bc limit now
  bot_bc[j] := limit(bot_bc[j], z=bot_depth):

  pdes[j] := {incomp[j], bot_bc[j], kin_bc[j], dyn_bc[j]}:

#  # Add assumptions
#  pdes[j] := pdes[j] union assumptions:
end do:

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
for j from leading_order to e_order do
  # Initial position
  ICs := ICs union {Eval(cat(eta__,j)(ts,x),theta(ts,x)=0) = 0}:
  # Initial velocities (with respect to each timescale)
  for l from 0 to t_num do
    ICs := ICs union {Eval(D[l+1](cat(eta__,j))(ts,x),theta(ts,x)=0)=0}:
  end do:
end do:
# Change leading order IC
ICs := ICs minus {Eval(cat(eta__,leading_order)(ts,x),theta(ts,x)=0)=0}
  union {Eval(cat(eta__,leading_order)(ts,x),theta(ts,x)=0) =a}:

const := {p, psi__p,a}:
exclude_vars := {theta(ts,x)}:

sols := MultipleScales:-SolveSystem(convert(pdes,list), trial_functions,
  orth_basis, const, 'exclude_vars'=exclude_vars,
  'assumptions'=assumptions, 'ICs'=ICs):

# Define t[j] relations
{seq(cat(t__,j)=e^j*t,j=0..t_num)}:
MultipleScales:-VerifySolution({INCOMP, limit(BOT_BC,z=bot_depth),
  KIN_BC, DYN_BC}, e_order, sols, %):

gen_sol, exclude_sol := MultipleScales:-CombineSolutions({'Eta(t,x)' =
  Eta(t,x), 'Phi(t,x,z)' = Phi(t,x,z)}, sols, 'exclude_vars'=exclude_vars):

unassign('Eta(t,x)', 'Phi(t,x,z)'):

print(gen_sol):
print('with'):
print(exclude_sol):
