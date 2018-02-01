#!/usr/local/maple2016/bin/maple -q
#
# Solves the Stokes Wave problem using the method of multiple scales.
# Solves the irrotational Euler equations with a free surface.
#
# Written for Maple 2016
# Thomas Zdyrski (tzdyrski@ucsd.edu)
# 12 January 2017

#restart:
##Order:=4:
#a = series(3*e + 4*e^2 + 12*e^3 + O(e^4),e);
#solve(%,e):
#e = convert(%, polynom);
##simplify(%,e^4 = 0);
#quit:

# Clear environment
restart:

# Set runtime parameters
e_order := 4: # highest order in epsilon to keep (leading order is
              # e_order 1)
t_num := e_order-1: # number of time scales to implement
debugging := false: # if true, turn debugging output on
inf_lim := true: # if true, set bottom boundary condition at -infinity;
  # otherwise, use finite depth

# Define form of pressure forcing
P(t,x) := 0:

# Define group of time scales
ts := seq(cat(t__,j)(t),j=0..t_num):

# Define aliases
alias(epsilon=e): # replace e with epsilon

# Define our system of equations
INCOMP := diff(Phi(t,x,z),x,x) + diff(Phi(t,x,z),z,z) = 0:
if(inf_lim) then
  BOT_BC := diff(Phi(t,x,z),z) = 0:
else
  BOT_BC := limit(diff(Phi(t,x,z),z),z=-h) = 0:
end if:
KIN_BC := diff(Eta(t,x),t) + diff(Eta(t,x),x)*diff(Phi(t,x,z),x) -
  diff(Phi(t,x,z),z)=0:
DYN_BC := -P(t,x) + Eta(t,x) + diff(Phi(t,x,z),t) +
  1/2*(diff(Phi(t,x,z),x)^2 + diff(Phi(t,x,z),z)^2)=0:

# Define Phi and Eta in a perturbation series
Phi := (t,x,z) -> add(cat(phi__,i)(ts,x,z)*e^i, i=1..e_order):
Eta := (t,x) -> add(cat(eta__,i)(ts,x)*e^i, i=1..e_order):

# Define t-dependence of t[j]
KIN_BC := simplify(KIN_BC, {seq(diff(cat(t__,j)(t),t) = e^j,
  j=0..t_num)}):
DYN_BC := simplify(DYN_BC, {seq(diff(cat(t__,j)(t),t) = e^j,
  j=0..t_num)}):

# Undefine t-dependence (so t[j] are just variables, not functions of
# t); this makes solving the systems easier
ts := seq(cat(t__,j),j=0..t_num):
tsLess := seq(cat(t__,j),j=1..t_num):
unassign(i):
KIN_BC := subs({seq(cat(t__,i)(t) = cat(t__,i),i=0..t_num)}, KIN_BC):
DYN_BC := subs({seq(cat(t__,i)(t) = cat(t__,i),i=0..t_num)}, DYN_BC):

# Taylor Expand
KIN_BC := convert(taylor(lhs(KIN_BC), z=0, e_order+1), polynom) = 0:
DYN_BC := convert(taylor(lhs(DYN_BC), z=0, e_order+1), polynom) = 0:

# Evaluate at surface
KIN_BC := eval(KIN_BC, z=Eta(t,x)):
DYN_BC := eval(DYN_BC, z=Eta(t,x)):

# Change equations to Diff form
INCOMP := convert(INCOMP , Diff):
BOT_BC := convert(BOT_BC, Diff):
KIN_BC := convert(KIN_BC, Diff):
DYN_BC := convert(DYN_BC, Diff):

# Collect terms order-by-order; remove terms above order $e_order$
KIN_BC := simplify(collect(KIN_BC,e), {e^(e_order+1)=0}):
DYN_BC := simplify(collect(DYN_BC,e), {e^(e_order+1)=0}):

# Collect terms order-by-order
unassign('i'):
for i from 1 to e_order do
  incomp[i] := coeff(lhs(INCOMP), e, i) = 0:
  bot_bc[i] := coeff(lhs(BOT_BC), e, i) = 0:
  kin_bc[i] := coeff(lhs(KIN_BC), e, i) = 0:
  dyn_bc[i] := coeff(lhs(DYN_BC), e, i) = 0:

  if(inf_lim) then
    bot_bc[i] := limit(bot_bc[i], z=-infinity):
  end if:

  pde[i] := incomp[i]:
  BCs[i] := bot_bc[i], kin_bc[i], dyn_bc[i]:
end do:

# Define argument of sin/cosine
theta := x-add(cat(t__,i)*cat(c__,i),i=0..t_num):

# Eliminate eta[1] from dyn_bc
isolate(dyn_bc[1], eta__1(ts,x)):
# Substitute eta[1] into kin_bc
eta_sol__1 := eta__1 = unapply(rhs(%), ts,x):
eval(kin_bc[1], %):
# Change to Diff form
comb_bc[1] := convert(%, Diff):

# Create orthogonal basis
unassign('i'):
phi_ansatz__1 := unapply(exp(z)*`A__1,1`(tsLess)*sin(theta), ts, x, z):

# Substitute orthogonal basis
comb_bc[1] := eval(comb_bc[1], {phi__1 = phi_ansatz__1}):

# Evaluate derivatives
comb_bc[1] := value(comb_bc[1]):

# Create assumptions
unassign('i'):
assumptions := `A__1,1`(tsLess) <> 0, theta <> 0, theta <> Pi/2:

# Solve PDE with BCs
sols[1] := solve({comb_bc[1], assumptions}, {`A__1,1`(tsLess),
  seq(cat(c__,i),i=0..t_num)}):

# Select solution traveling in +x direction (c[1] > 0)
# NOTE: this method is dangerous; it would be much better to restrict to
# subsets with c[1] > 0
sols[1] := sols[1][1]:

# Verify this is a solution
if(pdetest(sols[1], comb_bc[1]) <> 0) then
  error "False solution at 0th order":
  quit:
end if:

# Assign results to functions
assign(sols[1]):
phi__1 := unapply(value(phi_ansatz__1(ts,x,z)), ts, x, z):
eta__1 := unapply(value(rhs(eta_sol__1(ts,x))), ts, x):

unassign('n'):
## Start Loop
for n from 2 to e_order do
  if debugging then
    print("########################################################################"):
    print(cat("Order ",n)):
  end if:

  # Eliminate eta[n] from dyn_bc
  isolate(dyn_bc[n], cat(eta__,n)(ts,x)):

  # Substitute eta[n] into kin_bc
  cat(eta_sol__,n) := unapply(value(rhs(%)), ts,x):
  # Ensure that all derivatives are evaluating using previous solutions
  convert(kin_bc[n],Diff):
  eval(%, cat(eta__,n) = cat(eta_sol__,n)):

  # Change to Diff form
  comb_bc[n] := convert(%, Diff):

#  # Evaluate derivatives
#  comb_bc[n] := value(%):
#
#  # Simplify
#  comb_bc[n] := simplify(%, size):
#  comb_bc[n] := simplify(%, trig):

  # Create orthogonal basis
  unassign('i','j'):
  cat(phi_ansatz__,n) := unapply(
    add(exp(j*z)*cat(`A__`,n,`,`,j)(tsLess)*sin(j*theta),
    j=1..n), ts, x, z):

  # Substitute orthogonal basis
  comb_bc[n] := eval(comb_bc[n], {cat(phi__,n) = cat(phi_ansatz__,n)}):

  # Evaluate derivatives
  comb_bc[n] := value(comb_bc[n]):

  # Replace argument of sin/cos with theta so we can manipulate it
  comb_bc[n] := algsubs(theta=Theta,comb_bc[n]):

  # Combine and simplify
  combine(comb_bc[n], 'trig'):

  # Gather terms
  comb_bc[n] := collect(%, [sin(Theta),cos(Theta)]):

  # Solve each harmonic separately
  unassign('m'):
  trig_coeffs[n] := {}:
  for m from 1 to n do
    # Extract coefficients of m-th harmonic
    trig_coeffs[n] := trig_coeffs[n] union 
    { coeff(lhs(comb_bc[n]), cos(m*Theta)) = 0,
      coeff(lhs(comb_bc[n]), sin(m*Theta)) = 0 }:

  end do:

  # Create list of variables for which to solve
  unassign('i', 'j'):
  {seq(seq(cat(`A__`,j,`,`,i)(tsLess),i=1..j),j=1..n), cat(c__,n-1)}:
  indets(%):
  % minus {ts,x,z}:

  # Ensure coefficients of each harmonic vanish (by orthogonality)
  pdsolve(trig_coeffs[n] union {assumptions}, %):

  # Assign results
  assign(%):

  # Assign results to functions
  cat(phi__,n) := unapply(cat(phi_ansatz__,n)(ts,x,z), ts, x, z):
    # Ensure that all derivatives are evaluating using previous solutions
    cat(eta_sol__,n)(ts,x):
    convert(%,Diff):
    simplify(%):
  cat(eta__,n) := unapply(%, ts, x):

  # Verify this is a solution
  if(lhs(comb_bc[n]) <> 0) then
    error cat("False solution at ",n,"th order"):
    quit:
  end if:

end do:

unassign('i'):

# Clean up result
simplify(Eta(t,x)):
combine(%,'trig'):
Eta := unapply(collect(%,e),ts,x):

## Redefine epsilon
# Define epsilon to be the coefficient of the first harmonic, sin(theta)
Eta(ts,x):
algsubs(theta=Theta,%):
eps_old := coeff(%,cos(Theta)):
# Invert relation
eps_temp = series(eps_old + O(e^(e_order+1)),e):
solve(%,e):
#algsubs(Theta=theta,%):
eps_new := convert(%, polynom):

# Re-insert defintions of t[i] into theta
eval(theta, {seq(cat(t__,i) = e^i*t, i=0..t_num)}):
# Substitute new epsilon into theta
eval(%, e = eps_new):
subs(eps_temp = e, %):
 # Remove terms above order $e_order$
simplify(%, {e^(e_order+1)=0}):
theta_new := collect(%,e):

# Replace theta with temporary variable Theta
algsubs(theta=Theta, Eta(ts,x)):
# Substitute new epsilon into Eta
eval(%, e = eps_new):
subs(eps_temp = e, %):
# Remove terms above order $e_order$
simplify(%, {e^(e_order+1)=0}):
# Simplify
combine(%,'trig'):
Eta := unapply(collect(%,e),Theta,x):

# Print results
if debugging then
  print("########################################################################"):
end if:

print("Final Answer"):
print(Eta(Theta,x)):
print("with"):
print(Theta = theta_new):

## TODO: Add sin/cos solutions to eta
