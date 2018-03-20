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

# Taylor Expand
DUFFING := convert(taylor(lhs(DUFFING), z=0, e_order+1), polynom) = 0:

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
assumptions := {`A__1,1`(tsLess) <> 0}:

# Collect terms order-by-order
unassign('j'):
for j from leading_order to e_order do
  pdes[j] := {coeff(lhs(DUFFING), e, j) = 0}:
end do:

# Define trial functions
unassign('l','multiplier'):
trial_functions := {}:
multiplier:=0:
for j from leading_order to e_order do
  multiplier := multiplier + 1: 
  add(cat(`A__`,j,`,`,l)(tsLess)*sin(l*theta(ts)), l=1..multiplier)+
  add(cat(`B__`,j,`,`,l)(tsLess)*cos(l*theta(ts)), l=1..multiplier):
  convert(%,expsincos):
  trial_functions := trial_functions union {cat(y__,j)(ts) = %}:
end do:

orth_basis := {}:
multiplier:=0:
# Generate orthogonal basis
for j from leading_order to e_order do
  multiplier := multiplier + 1: 
  orth_basis := orth_basis union {cos(multiplier*theta(ts)),
    sin(multiplier*theta(ts))}: 
end do:

const := {nu}:
exclude_vars := {theta(ts)}:

MultipleScales:-SolveSystem(convert(pdes,list), trial_functions,
  orth_basis, 'assumptions'=assumptions, 'exclude_vars'=exclude_vars):

gen_sol, exclude_sol := MultipleScales:-CombineSolutions({'Y(t)' =
  Y(t)}, %, 'exclude_vars'=exclude_vars):

print(eval(gen_sol,1)):
print('with'):
print(exclude_sol):
