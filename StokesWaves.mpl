#!/usr/local/maple2016/bin/maple -q
#
# Solves the Stokes Wave problem using the method of multiple scales.
# Solves the irrotational Euler equations with a free surface.
#
# Written for Maple 2016
# Thomas Zdyrski (tzdyrski@ucsd.edu)
# 12 January 2017

# restart:
# with(PDEtools):
# ts := t[1]:
# 
# PDE := diff(phi[0](ts,x,z),x,x) + diff(phi[0](ts,x,z),z,z) = 0:
# BCs := D[3](phi[0])(ts,x,-1) = 0: #, D[1,1](phi[0])(ts,x,0) + D[3](phi[0])(ts,x,0) = 0:
# pdsolve({PDE, BCs}, HINT=f(z)*g(ts,x));
# quit

# Clear environment
restart:

# Set runtime parameters
e_order := 0: # highest order in epsilon to keep (leading order is
              # e_order 0)
t_num := e_order+1: # number of time scales to implement
display_functional_form := false: # if true, display functional form of
  # coefficients; otherwise, just display names
  # Note: It has trouble calculating the solutions eta[i] here because
  # it doesn't recognize integration variables shouldn't affect the ODE
  # solution. Thus, it is better to set this to 'false'.
debugging := true: # if true, turn debugging output on

# Define form of pressure forcing
P(t,x) := 0:

# Load Modules
with(DEtools):
with(PDEtools):

# Define group of time scales
ts := seq(t[j](t),j=1..t_num):
tsLess := seq(t[j](t),j=2..t_num):

# Hide t-dependence of t[i]'s in output
#declare(ts, quiet):

# Define aliases
alias(epsilon=e): # replace e with epsilon

# Define our system of equations
INCOMP := diff(Phi(t,x,z),x,x) + diff(Phi(t,x,z),z,z) = 0:
BOT_BC := limit(diff(Phi(t,x,z),z),z=-infinity) = 0:
KIN_BC := diff(Eta(t,x),t) + e*diff(Eta(t,x),x)*diff(Phi(t,x,z),x) -
  diff(Phi(t,x,z),z)=0:
DYN_BC := -P(t,x) + Eta(t,x) + diff(Phi(t,x,z),t) +
  e*1/2*(diff(Phi(t,x,z),x)^2 + diff(Phi(t,x,z),z)^2)=0:

# Define Phi and Eta in a perturbation series
Phi(t,x,z) := sum(phi[i](ts,x,z)*e^i, 'i'=0..e_order):
Eta(t,x) := sum(eta[i](ts,x)*e^i, 'i'=0..e_order):

# Define t-dependence of t[j]
KIN_BC := simplify(KIN_BC, {seq(diff(t[j](t),t) = e^(j-1), j=1..t_num)}):
DYN_BC := simplify(DYN_BC, {seq(diff(t[j](t),t) = e^(j-1), j=1..t_num)}):

# Undefine t-dependence (so t[j] are just variables, not functions of
# t); this makes solving the systems easier
ts := seq(t[j],j=1..t_num):
tsLess := seq(t[j],j=2..t_num):
unassign(i):
KIN_BC := subs({seq(t[i](t) = t[i],i=1..t_num)}, KIN_BC):
DYN_BC := subs({seq(t[i](t) = t[i],i=1..t_num)}, DYN_BC):
Phi(t,x,z) := sum(phi[i](ts,x,z)*e^i, 'i'=0..e_order):
Eta(t,x) := sum(eta[i](ts,x)*e^i, 'i'=0..e_order):

# Taylor Expand
KIN_BC := convert(taylor(lhs(KIN_BC), z=0, e_order+1), polynom) = 0:
DYN_BC := convert(taylor(lhs(DYN_BC), z=0, e_order+1), polynom) = 0:

# Evaluate at surface
#KIN_BC := eval(KIN_BC, z=e*Eta(t,x)):
#DYN_BC := eval(DYN_BC, z=e*Eta(t,x)):

## Change equations to Inert Diff form
INCOMP := convert(INCOMP , Diff):
BOT_BC := convert(BOT_BC, Diff):
KIN_BC := convert(KIN_BC, Diff):
DYN_BC := convert(DYN_BC, Diff):

# Collect terms order-by-order; remove terms above order $e_order$
KIN_BC := simplify(collect(KIN_BC,e), {e^(e_order+1)=0}):
DYN_BC := simplify(collect(DYN_BC,e), {e^(e_order+1)=0}):

# Collect terms order-by-order
unassign('i'):
for i from 0 to e_order do
  incomp[i] := coeff(lhs(INCOMP), e, i) = 0:
  bot_bc[i] := coeff(lhs(BOT_BC), e, i) = 0:
  kin_bc[i] := coeff(lhs(KIN_BC), e, i) = 0:
  dyn_bc[i] := coeff(lhs(DYN_BC), e, i) = 0:

#  odes[i] := {incomp[i], bot_bc[i], kin_bc[i], dyn_bc[i]}:
  odes[i] := incomp[i]:
  BCs[i] := bot_bc[i], kin_bc[i], dyn_bc[i]:
end do:

# Insert eigenfunction decomposition
unassign('i'):
odes[0] := eval(odes[0], {
  phi[0] =
    unapply(exp(z)*A(tsLess)*sin(x-sum(c[i]*t[i],i=1..t_num)), ts,x,z),
  eta[0] = 
    unapply(B(tsLess)*cos(x-sum(c[i]*t[i],i=1..t_num)),ts,x)
}):
BCs[0] := eval(BCs[0], {
  phi[0] =
    unapply(exp(z)*A(tsLess)*sin(x-sum(c[i]*t[i],i=1..t_num)), ts,x,z),
  eta[0] = 
    unapply(B(tsLess)*cos(x-sum(c[i]*t[i],i=1..t_num)),ts,x)
}):

# Create assumptions
assumptions := A(tsLess) <> 0, B(tsLess) <> 0,
  cos(x-t[1]*c[1]) <> 0, sin(x-t[1]*c[1]) <> 0:

unassign('i'):
solve({op(value({odes[0], BCs[0]})), assumptions}, {A(tsLess),
  B(tsLess), seq(c[i],i=1..t_num)});
quit:

# Solve leading order equation separately (since there is no
# compatibility condition
unassign('i','j'):
phi[0] := (ts,x,z) -> cosh(z+h)/sinh(h)*A(tsLess)*sin(x-sum(c[i]*t[i], i=1..t_num)):
eta[0] := (ts,x) -> A(tsLess)*sin(x-sum(c[j]*t[j], j=1..t_num)):

unassign('j'):
sols[0] := pdsolve(value(BCs[0]), {A(tsLess), seq(c[j],j=1..t_num)});

# Verify this is a solution
if(pdetest(sols[0], ode[0]) <> 0) then
  error "False solution at 0th order":
  quit:
end if:

# Assign results to y[0]
assign(sols[0]):

quit:
total_compat := {}:
unassign('i'):
## Start Loop
for i from 1 to e_order do
  if debugging then
    print("########################################################################"):
  #  print(y[0] + e*y[1] + e^2*y[2]):
    print(cat("Order ",i)):
  end if:
 
  # Convert D to diff so that we can combine functional dependencies
  ode[i] := convert(ode[i](ts), diff):

  # Replace t[1]+B(tsLess) with theta so we can manipulate it
  ode[i] := subs(t[1]+B(tsLess)=theta,ode[i]):

  # Combine and simplify
  combine(ode[i], 'trig'):

  # Gather terms
  ode[i] := collect(%, [sin(theta),cos(theta)]):

  # Undo replacement
  ode[i] := subs(theta = t[1]+B(tsLess),ode[i]):

  # Determine compatibility conditions to remove resonant terms
  compatibility[i] := [
    coeff(lhs(ode[i]), cos(t[1] + B(tsLess))) = 0,
    coeff(lhs(ode[i]), sin(t[1] + B(tsLess))) = 0]:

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
  ode[i] := simplify(lhs(ode[i]), compatibility[i]) = 0:

  # Solve ODE
  print({ode[i], assumptions}, eta[i](ts)):
  sols[i] := dsolve({ode[i], assumptions}, eta[i](ts)):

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
  # Note: if ODE is expressed in terms of integrals, this will fail.
  # Maple seems unable to realize variables of integration should not be
  # considered in coeff().

  # Verify this is a solution
  if(pdetest(sols[i], ode[i]) <> 0) then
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
