#!/home/tzdyrski/bin/maple -q
#
# Solves the Duffing oscillator using the method of multiple scales.
#
# Written for Maple 2017
# Thomas Zdyrski (tzdyrski@ucsd.edu)
# 19 March 2018

# Clear environment
restart:

# Load packages
read("MultipleScales.mpl"):

interface(ansi=true, errorbreak=2):

# Set runtime parameters
e_order := 3: # highest order in epsilon to keep (leading order is
              # e_order 1)
leading_order := 0: # Leading order of perturbation expansion for
                    # dependent variable
t_num := e_order-leading_order: # number of time scales to implement

# Define global order of expansions
Order := e_order+1:

## Define constants
#assume(e > 0, nu>0):
#constants := constants, e, nu:
#
## Hide tilde from variables with "assume" properties
#interface(showassumed=0):

# Define group of time scales dependent on t
ts__t := seq(cat(t__,j)(t),j=0..t_num):

# Define aliases
alias(epsilon=e): # replace e with epsilon

# Define our system of equations
DUFFING := diff(Y(t),t,t) + Y(t) + e*nu*Y(t)^3 = 0:

unassign('j'):
# Define dependent variables in a perturbation series
Y := unapply(add(cat(y__,j)(ts__t)*e^j,
  j=leading_order..e_order),t):

# Define t-dependence of t[j]
DUFFING := simplify(DUFFING, {seq(diff(cat(t__,j)(t),t) = e^j,
  j=0..t_num)}):

# Undefine t-dependence (so t[j] are just variables, not functions of
# t); this makes solving the systems easier
ts := seq(cat(t__,j),j=0..t_num):
tsLess := seq(cat(t__,j),j=1..t_num):
DUFFING := subs({seq(cat(t__,j)(t) = cat(t__,j),j=0..t_num)}, DUFFING):
Y := unapply(add(cat(y__,j)(ts)*e^j, j=leading_order..e_order),t):

# Change equations to Diff form
DUFFING := convert(DUFFING , Diff):

# Remove terms above order $e_order$
DUFFING := MultipleScales:-TruncateExpr(lhs(DUFFING),e_order) = 0:

# Expand equations for coeff()
DUFFING := expand(DUFFING):

# Create assumptions
assumptions := {`R__0,1` <> 0, `S__0,1` = 0, diff(theta(ts), t__0) = 1}:

# Collect terms order-by-order
unassign('j'):
for j from leading_order to e_order do
  pdes[j] := {coeff(lhs(DUFFING), e, j) = 0}:
end do:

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
  ICs := ICs union {Eval(cat(y__,j)(ts),theta(ts)=0) = 0}:
  # Initial velocities (with respect to each timescale)
  for l from 0 to t_num do
    ICs := ICs union {Eval(D[l+1](cat(y__,j))(ts),theta(ts)=0)=0}:
  end do:
end do:
# Change leading order IC
ICs := ICs minus {Eval(cat(y__,leading_order)(ts),theta(ts)=0)=0} union
  {Eval(cat(y__,leading_order)(ts),theta(ts)=0) = a}:

const := {nu,a}:
exclude_vars := {theta(ts)}:

sols := MultipleScales:-SolveSystem(convert(pdes,list), trial_functions,
  orth_basis, const, 'assumptions'=assumptions,
  'exclude_vars'=exclude_vars, 'ICs'=ICs):

# Define t[j] relations
{seq(cat(t__,j)=e^j*t,j=0..t_num)}:
MultipleScales:-VerifySolution({DUFFING}, e_order, sols, %):

gen_sol, exclude_sol := MultipleScales:-CombineSolutions({'Y(t)' =
  Y(t)}, sols, 'exclude_vars'=exclude_vars):

unassign('Y(t)'):

print(gen_sol):
print('with'):
print(exclude_sol):
