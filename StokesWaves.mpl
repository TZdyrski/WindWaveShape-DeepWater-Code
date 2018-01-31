#!/usr/local/maple2016/bin/maple -q
#
# Solves the Stokes Wave problem using the method of multiple scales.
# Solves the irrotational Euler equations with a free surface.
#
# Written for Maple 2016
# Thomas Zdyrski (tzdyrski@ucsd.edu)
# 12 January 2017

# Clear environment
restart:

# Set runtime parameters
e_order := 2: # highest order in epsilon to keep (leading order is
              # e_order 1)
t_num := e_order: # number of time scales to implement
display_functional_form := false: # if true, display functional form of
  # coefficients; otherwise, just display names
  # Note: It has trouble calculating the solutions eta[i] here because
  # it doesn't recognize integration variables shouldn't affect the PDE
  # solution. Thus, it is better to set this to 'false'.
debugging := false: # if true, turn debugging output on
inf_lim := true: # if true, set bottom boundary condition at -infinity;
  # otherwise, use finite depth

# Define form of pressure forcing
P(t,x) := 0:

# Define group of time scales
ts := seq(cat(t__,j)(t),j=1..t_num):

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
KIN_BC := simplify(KIN_BC, {seq(diff(cat(t__,j)(t),t) = e^(j-1),
  j=1..t_num)}):
DYN_BC := simplify(DYN_BC, {seq(diff(cat(t__,j)(t),t) = e^(j-1),
  j=1..t_num)}):

# Undefine t-dependence (so t[j] are just variables, not functions of
# t); this makes solving the systems easier
ts := seq(cat(t__,j),j=1..t_num):
tsLess := seq(cat(t__,j),j=2..t_num):
unassign(i):
KIN_BC := subs({seq(cat(t__,i)(t) = cat(t__,i),i=1..t_num)}, KIN_BC):
DYN_BC := subs({seq(cat(t__,i)(t) = cat(t__,i),i=1..t_num)}, DYN_BC):

# Taylor Expand
KIN_BC := convert(taylor(lhs(KIN_BC), z=0, e_order+1), polynom) = 0:
DYN_BC := convert(taylor(lhs(DYN_BC), z=0, e_order+1), polynom) = 0:

# Evaluate at surface
KIN_BC := eval(KIN_BC, z=e*Eta(t,x)):
DYN_BC := eval(DYN_BC, z=e*Eta(t,x)):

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
theta := x-add(cat(t__,i)*cat(c__,i),i=1..t_num):

# Eliminate eta[1] from dyn_bc
isolate(dyn_bc[1], eta__1(ts,x)):
# Substitute eta[1] into kin_bc
eta_sol__1 := eta__1 = unapply(rhs(%), ts,x):
eval(kin_bc[1], %):
# Change to Diff form
comb_bc[1] := convert(%, Diff):

# Create orthogonal basis
unassign('i'):
phi_ansatz__1 := unapply(exp(z)*A[1,1](tsLess)*sin(theta), ts, x, z):

# Substitute orthogonal basis
comb_bc[1] := eval(comb_bc[1], {phi__1 = phi_ansatz__1}):

# Evaluate derivatives
comb_bc[1] := value(comb_bc[1]):

# Create assumptions
unassign('i'):
assumptions := A[1,1](tsLess) <> 0, theta <> 0, theta <> Pi/2:

# Solve PDE with BCs
sols[1] := solve({comb_bc[1], assumptions}, {A[1,1](tsLess),
  seq(cat(c__,i),i=1..t_num)}):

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

total_compat := {}:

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

  # Create orthogonal basis
  unassign('i','j'):
  cat(phi_ansatz__,n) := unapply(
    sum(exp(j*z)*A[n,j](tsLess)*sin(j*theta),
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

  # Determine compatibility conditions to remove resonant terms
  compatibility[n] := [
    coeff(lhs(%), cos(Theta)) = 0,
    coeff(lhs(%), sin(Theta)) = 0]:

  # Undo replacement
  comb_bc[n] := algsubs(Theta=theta,comb_bc[n]):
  compatibility[n] := algsubs(Theta=theta,compatibility[n]):

  # Make sure compatibility condition isn't already satisfied
  if compatibility[n] <> {0 = 0} then

    # Solve compatibility equations
    unassign('j'):
    compat_sols[n] := pdsolve([op(compatibility[n]), assumptions],
      {seq(A[j,1](tsLess),j=1..n-1), cat(c__,n)}):

    # Assign results to y[n]
    assign(compat_sols[n]):

    # Substitute new results into previous orders
    unassign('k'):
    for k from 0 to n do
      cat(eta__,k)(ts,x) := eval(cat(eta__,k)(ts,x)):
      cat(phi__,k)(ts,x,z) := eval(cat(phi__,k)(ts,x,z)):
    end do:
  end if:

  quit:

  # Solve PDE with BCs
  sols[n] := solve({comb_bc[n], assumptions},
    {seq(A[n,j](tsLess),j=1..n), seq(cat(c__,i),i=n..t_num)}):

  # Select solution traveling in +x direction (c[1] > 0)
  # NOTE: this method is dangerous; it would be much better to restrict to
  # subsets with c[1] > 0
  sols[n] := sols[n][1]:

  # Verify this is a solution
  if(pdetest(sols[n], comb_bc[n]) <> 0) then
    error cat("False solution at ",n,"th order"):
    quit:
  end if:

  # Assign results to functions
  assign(sols[n]):
  cat(phi__,n) := unapply(cat(phi_ansatz__,n)(ts,x,z), ts, x, z):
  cat(eta__,n) := unapply(cat(eta_sol__,n)(ts,x), ts, x):

  quit:

  # For each current compatibility condition at this order...
  for j from 1 to numelems(compatibility[i]) do
    # ...and for each previous set of compatibility conditions...
    for k from 1 to i-1 do
      # ...simplify the current compatibility condition using all past
      # compatibility conditions...
      compatibility[i][j] := simplify(lhs(compatibility[i][j]),
        compatibility[k]) = 0:
    end do:
  end do:
  # We still need this simplify because the i=1 case will skip the
  # previous simplify loops
  compatibility[i] := simplify(compatibility[i]):

  # Make sure compatibility condition isn't already satisfied
  if compatibility[i] <> {0 = 0} then

    # Solve compatibility equations
    compat_sols[i] := dsolve([op(Flatten([entries(compatibility)])), assumptions]):

    # If we want the functional form, solve the compatibility equations
    if display_functional_form then

      # Assign results to y[i]
      assign(compat_sols[i]):

      # Substitute new results into previous orders
      unassign('k'):
      for k from 0 to i do
        eta[k](ts) := eval(eta[k](ts)):
        compatibility[k] := eval(compatibility[k]):
      end do:
    end if:
  end if:

  # Apply compatibility conditions
  pde[i] := simplify(lhs(pde[i]), compatibility[i]) = 0:

  # Solve PDE
  print({pde[i], assumptions}, eta[i](ts)):
  sols[i] := dsolve({pde[i], assumptions}, eta[i](ts)):

  ## Remove part proportional to homogeneous solutions (they're
  ## contained in the leading order solution

    # We probably have some sin(t[1]) as well as sin(t[1] + B); we need
    # to apply *only* the sum-to-product rule to break up sin(t[1] + B)
    # into sin(t[1])*cos(B) + cos(t[1])*sin(B), but we don't want to
    # break sin(3*t[1]) into a powers of sin(t[1])

    # First, expand all trig functions
    expand(op(sols[i])):
    # Get rid of trig functions of B (so they won't be re-combined with
    # sin(t[1]) or cos(t[1]) using product-to-sum rule
    subs([cos(B(tsLess)) = BC, sin(B(tsLess)) = BS],%):
    # Combine trig of t[1] using multiple angle formulas
    combine(%, 'trig'):
    # Resubstitute trig functions of B 
    subs([BC = cos(B(tsLess)), BS = sin(B(tsLess))],%):
  leading_coeffs := {
    coeff(rhs(%), cos(t[1])) = 0,
    coeff(rhs(%), sin(t[1])) = 0 }:
  # Solve equations to remove homogeneous solutions
  solve(leading_coeffs, [_F1(tsLess),_F2(tsLess)]):
  assign(%):
  # Note: if PDE is expressed in terms of integrals, this will fail.
  # Maple seems unable to realize variables of integration should not be
  # considered in coeff().

  # Verify this is a solution
  if(pdetest(sols[i], pde[i]) <> 0) then
    error cat("False solution at ",i,"th order"):
    quit:
  end if:

  if display_functional_form then
    # Assign results to y[i]
    assign(sols[i]):
  end if:
end do:

# Now assign solutions
for i from 1 to e_order do
  assign(sols[i]):
end do:

print("########################################################################"):
print("Final Answer"):
unassign('i'):
print(sum(eta[i](ts)*e^i,i=0..e_order)):
if not display_functional_form then
  print("with"):
  print(compat_sols[e_order]):
end if:
