#!/home/tzdyrski/bin/maple -q
#
# Solves the Stokes Wave problem using the method of multiple scales.
# Solves the irrotational Euler equations with a free surface.
#
# Written for Maple 2017
# Thomas Zdyrski (tzdyrski@ucsd.edu)
# 12 January 2017

# Clear environment
restart:

interface(ansi=true, errorbreak=2):

# Set runtime parameters
e_order := 7: # highest order in epsilon to keep (leading order is
              # e_order 1)
t_num := e_order-1: # number of time scales to implement
debugging := false: # if true, turn debugging output on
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

# Define local procedures
SolvingVars := proc(eqn_sys) local i,j:
  description "Return a set of variables which appear in the input eqn_sys and for which we should solve":

  # Create list of variables for which to solve
  unassign('i', 'j'):
  {seq(seq(cat(`A__`,j,`,`,i)(tsLess),i=1..j),j=1..n),
   seq(seq(cat(`B__`,j,`,`,i)(tsLess),i=1..j),j=1..n)} union
   {theta_Solved(ts,x)}:
  indets(%):
  % intersect indets(eqn_sys,`assignable`):

  remove(type,%,constant):
  % minus {ts,x,z}:

  return %:
end proc:

PruneSols := proc(sol_set) local sols:
  description "Ensure solution set is single-valued and simplified":

  # If input is empty, return
  if {sol_set} = {} then
    return:
  end if:

  sols := sol_set:

  # If more than one solution is found, we have a set of sets
  if type(sols[1],set) then
    # remove any sets containing imaginary solutions
    sols := remove(has,{sols},I):

    # Remove any left-moving waves
    for sol_set in sols do
      select(expr -> has(lhs(expr), theta(ts,x)), sol_set, theta(ts,x)):
      rhs(%[1]):
      if signum(coeff(%,x)) = signum(coeff(%,t__0)) then
        sols := sols minus sol_set:
      end if:
    end do:

    # then, choose the first one
    sols := sols[1]:
  end if:

  # It's possible we'll have both exponentials and trig functions;
  # convert all trigh to exp
  convert(%, expsincos):

  return(%):
end proc:

EvalThetaDerivs := proc(eqn_sys, theta_Solved)
  description "Simplify derivites with respect to theta in the input eqn_sys using the function theta_Solved such that theta=theta_Solved":

  eqn_sys:
  evalindets(convert(%,D), typefunc(anything,
    typefunc(identical(theta),specindex(posint,D))), eval, {theta =
    theta_Solved}):
  convert(%,diff):

  return %:
end proc:

TruncateExpr := proc(expr, trunc_order)
  description "truncate expression to order trunc_order":

  # Replace e (a constant) with a temporary (non-constant) variable,
  # e_var, so we can convert to a series
  subs(e = e_var, expr):
  # Remove terms above order $e_order$
  convert(series(%+O(e_var^(trunc_order+1)),e_var), polynom):
  # Undo replacement of e with temporary variable e_var
  subs(e_var = e, %):

  return %:
end proc:

TrigExpand := proc(expr) local j:
  description "Expand trig functions but doesn't expand multiples of theta":

  unassign('j'):
  expr:
  # Replace j*theta with theta__j
  subs(seq(j*theta(ts,x)=cat(theta__,j)(ts,x),j=e_order..1,
    -1), %):
  # Expand trig so that any sin(theta + phi__p) terms are split
  expand(%):
  # Undo replacement of j*theta with theta__j
  subs(seq(cat(theta__,j)(ts,x)=j*theta(ts,x),j=e_order..1,
    -1), %):

  return %:
end proc:

UnapplyFuncs := proc(expr) local eqtn, output:
  description "Given a set of equalities with names or functions on the LHS and algebraic expressions on the RHS, unapply any functions on the LHS":

  # If input is empty, return
  if {expr} = {} then
    return:
  end if:

  # Make sure this is a set of equations
  if not type(expr, set({name,function}=algebraic)) and not type(expr,
    list({name,function}=algebraic)) then

    error "Input expr must be a set or list of equations; LHS must be a name or function, while the RHS must be an algebraic expression":
  end if:

  # Return set of equations
  output := {};

  # Convert list to set
  convert(expr, set):

  for eqtn in % do
    eqtn:

    if lhs(eqtn) = rhs(eqtn) then
      # If LHS = RHS, no point assigning; doing so for functions
      # introduces infinite recursion problems
      next:
    end if:

    # Check if LHS(eqtn) is a function
    if type(lhs(eqtn), function) then
      'op(0,lhs(eqtn))' = unapply(rhs(eqtn), op(lhs(eqtn))):
      output := output union {%}:
    else
      output := output union {eqtn}:
    end if:
  end do:

  return output:

end proc:

# Define our system of equations
INCOMP := diff(Phi(t,x,z),x,x) + diff(Phi(t,x,z),z,z) = 0:
BOT_BC := diff(Phi(t,x,z),z) = 0:
KIN_BC := diff(Eta(t,x),t) + diff(Eta(t,x),x)*diff(Phi(t,x,z),x) -
  diff(Phi(t,x,z),z)=0:
DYN_BC := P(t,x) + Eta(t,x) + diff(Phi(t,x,z),t) +
  1/2*(diff(Phi(t,x,z),x)^2 + diff(Phi(t,x,z),z)^2)=0:

# Define Phi and Eta in a perturbation series
Phi := unapply(add(cat(phi__,i)(ts__t,x,z)*e^i, i=1..e_order),t,x,z):
Eta := unapply(add(cat(eta__,i)(ts__t,x)*e^i, i=1..e_order),t,x):
P := unapply(add(cat(p__,i)(ts__t,x)*e^i, i=1..e_order),t,x):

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
unassign(i):
KIN_BC := subs({seq(cat(t__,i)(t) = cat(t__,i),i=0..t_num)}, KIN_BC):
DYN_BC := subs({seq(cat(t__,i)(t) = cat(t__,i),i=0..t_num)}, DYN_BC):
Phi := unapply(add(cat(phi__,i)(ts,x,z)*e^i, i=1..e_order),t,x,z):
Eta := unapply(add(cat(eta__,i)(ts,x)*e^i, i=1..e_order),t,x):

# Change equations to Diff form
INCOMP := convert(INCOMP , Diff):
BOT_BC := convert(BOT_BC, Diff):
KIN_BC := convert(KIN_BC, Diff):
DYN_BC := convert(DYN_BC, Diff):

# Remove terms above order $e_order$
KIN_BC := TruncateExpr(lhs(KIN_BC),e_order) = 0:
DYN_BC := TruncateExpr(lhs(DYN_BC),e_order) = 0:

# Expand equations for coeff()
KIN_BC := expand(KIN_BC):
DYN_BC := expand(DYN_BC):

# Collect terms order-by-order
unassign('i'):
for i from 1 to e_order do
  incomp[i] := coeff(lhs(INCOMP), e, i) = 0:
  bot_bc[i] := coeff(lhs(BOT_BC), e, i) = 0:
  kin_bc[i] := coeff(lhs(KIN_BC), e, i) = 0:
  dyn_bc[i] := coeff(lhs(DYN_BC), e, i) = 0:

  # Evaluate bot_bc limit now
  bot_bc[i] := limit(bot_bc[i], z=bot_depth):

  pde[i] := incomp[i]:
  BCs[i] := bot_bc[i], kin_bc[i], dyn_bc[i]:
end do:

# Create assumptions (c__0 will have solutions {-1,1}
unassign('i'):
assumptions := {`A__1,1`(tsLess) <> 0, `B__1,1`(tsLess) = 0,
  theta(ts,x) <> 0, diff(theta(ts,x),x) = 1}:

theta_Solved := theta:

unassign('n'):
## Start Loop
for n from 1 to e_order do
  if debugging then
    print(`########################################################################`):
    print(cat(`Order `,n)):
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
  if bot_depth <> -infinity then
    add(cosh(j*(z-bot_depth))*cat(`A__`,n,`,`,j)(tsLess)*
      sin(j*theta(ts,x)), j=1..n) +
    add(cosh(j*(z-bot_depth))*cat(`B__`,n,`,`,j)(tsLess)*
      cos(j*theta(ts,x)), j=1..n):
  else
    add(exp(j*z)*cat(`A__`,n,`,`,j)(tsLess)*sin(j*theta(ts,x)), j=1..n)+
    add(exp(j*z)*cat(`B__`,n,`,`,j)(tsLess)*cos(j*theta(ts,x)), j=1..n):
  end if:
  convert(%,expsincos):
  cat(phi_ansatz__,n) := unapply(%, ts, x, z):

  # Substitute orthogonal basis
  comb_bc[n] := eval(comb_bc[n], {cat(phi__,n) = cat(phi_ansatz__,n)}):

  # Determine pressure at this order
  p*cat(eta__,n-1)(ts,x):

  # Combine trig functions so we only shift things like sin(2*theta) ->
  # sin(2*theta + psi__p), and not 2*sin(theta)*cos(theta) ->
  # 2*sin(theta+psi__p)*cos(theta+psi__p)
  combine(%,trig):

  # Replace a*theta with a*theta + psi__p
  # Note: here we need to replace theta with another variable or else
  # applyrule will recursively replace a*theta -> a*theta + psi__p
  # infinitely many times
  applyrule([sin(a::integer*theta(ts,x)+b::anything) = sin(a*Theta(ts,x) +
    b + psi__p),cos(a::integer*theta(ts,x)+b::anything) =
    cos(a*Theta(ts,x) + b + psi__p)], %):
  # Undo replacement
  subs(Theta(ts,x) = theta(ts,x),%);
  cat(p__,n) := unapply(%, ts, x):

  # Evaluate derivatives
  value(comb_bc[n]):

  # Evaluate theta derivatives
  EvalThetaDerivs(%,theta_Solved):

  # Combine and simplify
  combine(%, trig):

  # Expand trig so that any sin(theta + phi__p) terms are split
  comb_bc[n] := TrigExpand(%):

  # Solve each harmonic separately
  unassign('m'):
  trig_coeffs[n] := {}:
  for m from 1 to n do
    # Extract coefficients of m-th harmonic
    trig_coeffs[n] := trig_coeffs[n] union 
    { coeff(lhs(comb_bc[n]), cos(m*theta(ts,x))) = 0,
      coeff(lhs(comb_bc[n]), sin(m*theta(ts,x))) = 0 }:
  end do:

  # Simplify equations
  simplify(trig_coeffs[n]):

  # Expand
  expand(%):

  # Make sure pde_sys only has differential equations
  pde_sys,alg_sys := selectremove(has, %, diff);

  # Apply assumptions
  pde_sys := pde_sys union eval(assumptions):

  # Evaluate theta derivatives again
  pde_sys := eval(pde_sys, {theta(ts,x) = theta_Solved(ts,x)}):

  unassign('pde_sols', 'alg_sols'):
# First, solve algebraic equations
  if alg_sys <> {} then
    vars := SolvingVars(alg_sys):

    unassign('alg_subs'):
    # Ensure coefficients of each harmonic vanish (by orthogonality)
    alg_subs := solve(alg_sys, vars):

    # Ensure we have only one, simplified solution set
    alg_sols := PruneSols(alg_subs):

    # Assign results
    alg_subs := UnapplyFuncs(alg_subs):
    assign(alg_subs):
  end if:

# Next, solve differnetial equations
  if pde_sys <> {} then
    # Create list of variables for which to solve
    vars := SolvingVars(pde_sys):

    unassign('pde_sols'):
    # Ensure coefficients of each harmonic vanish (by orthogonality)
    pde_sols := pdsolve(pde_sys, vars):
    pde_sols := op(value({pde_sols})):

    # Ensure we have only one, simplified solution set
    pde_sols := PruneSols(pde_sols):

    # Assign results
    pde_sols := UnapplyFuncs(pde_sols):
    assign(pde_sols):
  end if:

  # Make sure solution set is not empty
  if({pde_sols, alg_sols}  = {}) then
    error cat(`No solution found at order `, n):
  end if:

  if n = 1 then
    # Assign theta solution to theta_Solved
    theta_Solved := unapply(theta(ts,x),ts,x):
  end if:

  # Ensure theta_Solved is fully evaluated
  theta_Solved := unapply(eval(theta_Solved(ts,x)),ts,x):

  # Remove theta solutions
  unassign('theta'):

  # Assign results to phi__n
  cat(phi__,n) := unapply(cat(phi_ansatz__,n)(ts,x,z), ts, x, z):

  # Apply solution to eta__n
  # Ensure that all derivatives are evaluating using previous solutions
  convert(cat(eta_sol__,n)(ts,x),Diff):
  value(%):

  # Evaluate theta derivatives
  EvalThetaDerivs(%,theta_Solved):

  # Combine trig functions
  combine(%, trig):

  # Assign results to eta__n
  cat(eta__,n) := unapply(%, ts, x):

  # For n > 1, remove the homogenous term
  if n > 1 then

    # Expand trig functions in eta__n
    cat(eta__,n)(ts,x):
    TrigExpand(%):

    # Collect first harmonic terms
    {coeff(%,sin(theta(ts,x))),coeff(%,cos(theta(ts,x)))}:

    # Set homogenous terms equal to zero
    dsolve(%,{cat(`A__`,n,`,1`), cat(`B__`,n,`,1`)}):

    # Assign results
    assign(%):

    # Re-apply results to phi__n and eta__n
    combine(cat(phi__,n)(ts,x,z), trig):
    cat(phi__,n) := unapply(%, ts, x, z):
    combine(cat(eta__,n)(ts,x), trig):
    cat(eta__,n) := unapply(%, ts,x):

  end if:

  ## Verify this is a solution
  # Note: we only need to check KIN_BC and DYN_BC; INCOMP and BOT_BC are
  # automatically satisified by our basis functions
  convert({KIN_BC, DYN_BC},Diff):
  # Evaulate indeterminate "diff"s
  value(%):

  # Evaluate theta derivatives
  EvalThetaDerivs(%,theta_Solved):

  # Re-insert defintions of t[i] into theta
  eval(%, {seq(cat(t__,i) = e^i*t, i=0..n)}):

  # Remove terms above order n
  expand(%):
  simplify(%, {e^(n+1)=0}):

  # Simplify expressions
  convert(%, expsincos):
  simplify(%):

  if(% <> {0=0}) then
    error cat(`False solution at `,n,`th order`):
    quit:
  end if:

end do:

unassign('i'):

# Clean up result
simplify(Eta(t,x)):
subs({seq(cat(t__,i)(t) = cat(t__,i),i=0..t_num)}, %):
full_Eta := combine(%,trig):

# In order to redefine nonlinearity parameter, evaluate Eta at t=0
simplify(Eta(t,x)):
eval(%, {seq(cat(t__,i) = 0,i=0..t_num)}):
combine(%,trig):
# Expand trig functions using sum rule
TrigExpand(%):
# Define nonlinearity parameter (in terms of e) to be the coefficient of
# the first harmonic, cos(theta) or sin(theta)
{coeff(%, cos(theta(seq(0,i=0..t_num),x))), coeff(%,
  sin(theta(seq(0,i=0..t_num),x)))}:
# If Eta had only a primary sin OR a primary cosine, one of
# the preceding should be zero; remove this one
% minus {0}:
# Now, convert the set to a single element; if there were both a primary
# sin AND a primary cosine term, choose the one with the lowest degree
# epsilon
convert(%,list):
%[min[index](map(ldegree,%,e))]:
nonlin_param_def := %:

# Define nonlinearity parameter (in terms of e) to be half the wave height
#nonlin_param_def := 1/2*( algsubs(theta(ts,x) = 0, full_Eta) -
#  algsubs(theta(ts,x) = Pi, full_Eta)):

# Collect by order and simplify
nonlin_param_def := collect(nonlin_param_def, e, simplify):
# Replace e (a constant) with a temporary (non-constant) variable,
# e_var, so we can invert
nonlin_param_def := subs(e = e_var, nonlin_param_def):
#Convert to a series
nonlin_param_def := series(% + O(e_var^(e_order+1)),e_var):

# Make inverting the series computationally easier by replacing epsilon
# coefficients with constants
seq(assign(cat(eps_coeff__,i), coeff(nonlin_param_def, e_var^i)),
i=1..e_order):
eps_new = subs(seq(coeff(nonlin_param_def, e_var^i) = cat(M__,i),
i=1..e_order), nonlin_param_def):

# Invert relation from eps_new(e) to e(eps_new)
solve(%,e_var):
# If more than one solution is found, we have a set of sets; remove
# any sets containing imaginary solutions; then, choose the first one
if numelems({%}) > 1 then
  remove(has,{%},I):
  %[1]:
end if:

# Undo replacement of coefficients with constants
subs(seq(cat(M__,i) = cat(eps_coeff__,i), i=1..e_order), %):
# Redefine nonlinear parameter in terms of eps_new
nonlin_param_def := convert(%, polynom):
# Undo replacement of e with temporary variable e_var
nonlin_param_def := subs(e_var = e, nonlin_param_def):

# Evaluate theta
theta_Solved(ts,x):
# Re-insert defintions of t[i] into theta
eval(%, {seq(cat(t__,i) = e^i*t, i=0..t_num)}):
# Substitute new epsilon into theta
eval(%, e = nonlin_param_def):
subs(eps_new = e, %):
# Re-insert defintions of t[i] into theta (again)
eval(%, {seq(cat(t__,i) = e^i*t, i=0..t_num)}):
# Taylor expand in t to make sure we don't have any *functions* of epsilon
convert(taylor(%, t=0, e_order+1),polynom):
# Remove terms above order $e_order$
expand(%):
TruncateExpr(%,e_order):
theta_new := collect(%,[e,t], simplify):

# Substitute new epsilon into Eta
eval(full_Eta, e = nonlin_param_def):
subs(eps_new = e, %):

# Now, the coeffs of cos/sin may have functions of t[i]; since these
# would imply higher precision than we really have, Taylor expand the
# coefficients

  # Replace theta(ts,x) with a constant Theta so it won't be expanded
  algsubs(theta(ts,x)=Theta,%):
  # Re-insert defintions of t[i] into theta
  eval(%, {seq(cat(t__,i) = e^i*t, i=0..t_num)}):
  # Taylor expand
  convert(taylor(%,t=0,e_order+1),polynom):
  # Undo replacement
  algsubs(Theta=theta(ts,x),%):

# Remove terms above order $e_order$
expand(%):
TruncateExpr(%,e_order):
# Simplify
combine(%,trig):
# Replace theta(ts,x) with Theta to make it look nicer
algsubs(theta(ts,x) = Theta, %):
# Collect terms and simplify
Eta := unapply(collect(%,
[e,seq(cos(i*Theta),i=1..e_order),seq(sin(i*Theta), i=1..e_order)],
simplify),Theta,x):

# Print results
if debugging then
  print(`########################################################################`):
end if:

print(`Final Answer`):
print(Eta(Theta,x)):
print('with'):
print(Theta = theta_new):
