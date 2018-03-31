# MODULE MultipleScales
#
# DESCRIPTION
# - A package used for solving systems of nonlinear partial differential
#   equations using the Method of Multiple Scales
#
# Written for Maple 2017
# Thomas Zdyrski (tzdyrski@ucsd.edu)
# 12 March 2018

MultipleScales := module()
description "Solves a system of nonlinear pdes using the Method of Multiple Scales":
option package:
local
  AppendSols,
  BasisCoeff,
  ExtractCoeffs,
  IndependentVars,
  MapRhs,
  PruneSols,
  SolveOrder,
  SolvingVars,
  ToAnalytic,
  TrigCoeff,
  TrigExpand,
  UniqueName,
  counter,
  UnapplyFuncs:

export
  CombineSolutions,
  EvalSolutions,
  RemoveHom,
  SolveSystem,
  TruncateExpr,
  UnitTests,
  VerifySolution:

AppendSols := proc(
  existing_sols::Or(set,list)({name,function}=algebraic),
  new_sols::Or(set,list)({name,function}=algebraic),
  exclude_vars::Or(set,list):={},
  $)
local
  evaluated_existing:

description "Use all solutions found in `new_sols` and not in `exclude_vars` to evaluate `existing_sols`; then, append new_sols":

  # Evaluate right-hand-side of `existing_sols` using `new_sols`; only
  # evaluate derivatives of `exclude_vars`
  evaluated_existing := MapRhs(EvalSolutions, existing_sols, new_sols,
    exclude_vars):

  # We should only append `new_sols` that don't appear in
  # `existing_sols` in order to prevent multiple definitions
  remove(expr -> member(lhs(expr), map(lhs, existing_sols)), new_sols):

  # Append `new_sols` to `existing_sols`
  [op(evaluated_existing), op(%)]:

  return %:

end proc:

BasisCoeff := proc(
  expr::algebraic,
  basis_func::function,
  var_integration::name:=NULL,
  {limits::algebraic:=infinity},
  $)
local
  int_var,
  int_func,
  expr_repl,
  basis_func_repl,
  integrand,
  regulator,
  normaliz:

description "Compute the coefficients of a basis function `basis_func` in and expression `expr` using the Hermitian inner product of the two functions. If `basis_func` depends on multiple variables, `var_integration` must be the name of the variable over which to integrate. Integration limits are specified by `limits` (default: infinity) such that integration takes place from -`limits` to +`limits`.":

  # Define integration variable
  int_func := var_integration:

  if int_func = NULL then
    # Determine integration variable as argument of basis_func
    int_func := op(basis_func);

    # It's possible the argument of basis_func is of the form c*f(x)
    # with c a constant; we only want f(x)
    indets(int_func, function):

    if % = {} then
    # It's possible the argument of basis_func is of the form c*x with
    # c a constant; we only want x
      indets(int_func, name):
    end if:

    # Convert set to series
    int_func := op(%):

    if numelems({%}) <> 1 then
      # Could not determine variable of integration
      error "Could not determine variable of integration; if either function depends on multiple variable, `var_integration` must be passed":
    else
      # Replace argument of basis_func (possibly another function) with
      # a new variable, int_var
      basis_func_repl := algsubs(int_func = int_var, basis_func):

      # This is sort of hack-y: convert to D notation so that we don't
      # substitute into derivatives (since substituting diff(f(x),x) to
      # diff(int_var,x) would be identically zero.
      convert(expr, D):
      expr_repl := algsubs(int_func = int_var, %):

    end if:
  end if:

  # Calculate normalization of basis_func_repl
  basis_func_repl*conjugate(basis_func_repl)*exp(-regulator*int_func^2):
  normaliz := int(%,int_var=-limits..limits):

  # Apply Gaussian regulator
  expr_repl*conjugate(basis_func_repl)*exp(-regulator*int_func^2):

  # Calculate Hermitian inner product
  int(%,int_var=-limits..limits):

  # Normalize
  %/normaliz:

  # Take limit of regulator
  limit(%,regulator=0, right):

  # Undo replacement
  normaliz := algsubs(int_var = int_func, %):

  return %:

end proc:

EvalSolutions := proc(
  exprs,
  solutions::Or(set,list)({name,function}=algebraic),
  only_derivs::Or(set,list)({name,function}):={},
  $)
local
  eval_fcns,
  exclude_fcns:

description "Evaluates `exprs` using `solutions`; any functions in `only_derivatives` will only have their derivatives evaluated, but their value will not be substituted otherwise":

  # Remove any `only_derivs` from `solutions`
  exclude_fcns, eval_fcns := selectremove((expr,arg) ->
    member(lhs(expr),arg), solutions, only_derivs):

  # Unapply solutions to get them in functional form
  eval_fcns := UnapplyFuncs(eval_fcns):
  exclude_fcns := UnapplyFuncs(exclude_fcns):

  # Insert `solutions` to be evaluated
  eval['recurse'](convert(exprs,Diff), eval_fcns):

  # This is sort of hack-y: if we're evaluating ICs like
  # Eval(cos(f(x))*D(f)(x),f(x)=0), we want to simplify when possible
  # (so cos(f(x)) = 1), but we don't want to replace f(x)=0 in the
  # derivatives; ideally, the ICs would be expressed differntly, but for
  # now, we can get around this by converting to D notation. Then,
  # eval won't substitute f(x)=0 into D(f)(x), as desired.
  convert(%,D);

  # Evaluate derivatives
  value(%):

  # Evaluate derivatives of `only_derivs` functions (derivative of
  # function with single arg)
  evalindets(convert(%,D),
    typefunc(typefunc({map(identical,map2(op,0,only_derivs))},identical(D))), eval,
    exclude_fcns):

  # Evaluate derivatives of `only_derivs` functions (derivative of
  # function with multiple args)
  evalindets(convert(%,D),
    typefunc(typefunc({map(identical,map2(op,0,only_derivs))},specindex(posint,D))),
    eval, exclude_fcns):

  # Convert back to diff (otherwise SolvingVars can miss functions)
  convert(%, 'diff'):

  return %:

end proc:

ExtractCoeffs := proc (
  exprs::Or(set,list)(algebraic),
  orth_basis::Or(set,list)(function),
  extract_type::{"trig","innerProduct"}:="trig",
  {exclude_vars::Or(set,list):={},
  limits::algebraic:=Pi},
  $)
local
  simp_exprs,
  basis_coeffs:

description "Given a set or list of functions `orth_basis`, extract the components of each basis function from each element of set/list `exprs`.  If `extract_type` is 'trig' (default), then `orth_basis` should be trigonometric functions and `exclude_vars` should consist of the arguments to `orth_basis`. If `extract_type` is `innerProduct`, a hermitian inner product is used to calculate the coefficients of `orth_basis` and `limits` (default Pi) are the +/- limits of integration; note: `innerProduct` is much slower than `trig`.":

  # Isolate coefficients of basis functions
  if extract_type = "trig" then
    map2(op@map2, TrigCoeff, exprs, orth_basis, exclude_vars):
  else
    map2(op@map2, BasisCoeff, exprs, orth_basis, ':-limits'=limits):
  end if:

  # Set each coefficient equal to zero
  basis_coeffs := map(expr -> expr = 0, %):

  # Ensure we've actually populated basis_coeffs
  if basis_coeffs = {0=0} then
    error "Provided orthogonal basis not present in PDE system: if using option `trig`, ensure the arguments are included in the `exclude_vars` list.":
  end if:

  return basis_coeffs:

end proc:

IndependentVars := proc(
  exprs::Or(set,list),
  $)
local
  arguments:

description "Return a set of variables which appear as parameters of functions in set of equations or inequations `eqn_sys`":

  # Select all functions
  indets(exprs,function):

  # It's possible we have functions of functions of ... of arguments;
  # recursively select arguments the list of arguments doesn't change
  arguments := %:
  while 1 = 1 do
    map(op, arguments):

    if % = arguments then
      arguments := %:
      break:
    end if:

    arguments := %:
  end do:
  

  # It's possible we have some constants now; remove them
  indets(%, assignable):

  return %:

end proc:

MapRhs := proc (
  fcn::Or(procedure,name),
  equn::Or(equation,{set,list}(equation))
  )
local
  rest_args:
description "Maps function `fcn` to the right-hand-side of `equn`":

  # It seems the special variable `_rest` can't be accessed inside a
  # `map` command; instead, store the result to a temporary variable
  # `rest_args` that can be accessed with `map`
  rest_args := _rest:
  
  map(expr -> lhs(expr) = fcn(rhs(expr), rest_args), equn):

end proc:

PruneSols := proc(
  sol_set::seq(Or(set,list)(Or(`=`,`<>`))),
  $)
local
  sols,
  solution:
description "Ensure solution set is single-valued and simplified":

  # If input is empty, return
  if {sol_set} = {} then
    return:
  end if:

  sols := sol_set:

  # If more than one solution is found, we have a set of sets
  if type(sols[1],set) then
    # Remove any sets containing imaginary solutions
    sols := remove(has,{sols},I):

    # Then, choose the first one
    sols := sols[1]:
  end if:

  # It's possible we'll have both exponentials and trig functions;
  # convert all trigh to exp
  convert(%, expsincos):

  return(%):
end proc:

SolveOrder := proc(
  PDEs::{set,list}(Or(`=`, `<>`)),
  trial_functions::Or(set,list)({name,function}=algebraic),
  orth_basis::Or(set,list)(function),
  solving_order::integer,
  const::Or(set,list):={},
  {exclude_vars::Or(set,list):={},
   assumptions::Or(set,list):={},
   ICs::Or(set,list):={}},
  $)
local
  pdes,
  basis_coeffs,
  m,
  pde_sys,
  vars,
  pde_sols:
description "Solve a set\list of partial differential equations `PDEs` using a set\list of trial functions `trial_functions` of the form `function(args) = expression`. The equation will be solved by projecting onto an orthogonal basis `orth_basis` consisting of functions present in `trial_functions`. `solving_order` denotes which order in the perturbative parameter `PDEs` satisfies. `const` is a set of constants that should not be solved for (arbitrary constants of the problem).  `exclude_vars` are functions/variables whose values should not be substituted into the answer (though derivative of these quantities will still be evaluated). It is important to include the arguments of `orth_basis` in `exclude_vars` so terms can properly be matched. That is, if `orth_basis` contains functions that have depend on a function `f(x)`, then `f(x)` must be in `orth_basis`. Additionally, `assumptions` are any additional assumptions that should be imposed on the system. Finally, `ICs` are any initial conditions to be imposed.":

  # Insert trial functions
  EvalSolutions(PDEs, trial_functions, exclude_vars):

  # Move rhs to lhs
  map(expr -> lhs(expr) - rhs(expr) = 0, %):

  # Extract coefficients of orth_basis
  ExtractCoeffs(map(lhs,%), orth_basis, ':-exclude_vars'=exclude_vars):

  # Create pde system by adding assumptions and initial conditions
  pde_sys := [op(%), op(EvalSolutions([op(assumptions), op(ICs)], trial_functions,
    exclude_vars))]:

  # Create list of variables for which to solve
  vars := SolvingVars(pde_sys, const):

  unassign('pde_sols'):
  # Ensure coefficients of each harmonic vanish (by orthogonality)
  pde_sols := PDEtools:-Solve(pde_sys, vars):
  pde_sols := op(value({pde_sols})):

  # Make sure solution set is not empty
  if({pde_sols}  = {}) then
    error cat(`No solution found at order `, solving_order):
  end if:

  return pde_sols:

end proc:

SolvingVars := proc(
  eqn_sys::Or(set,list)(Or(`=`,`<>`)),
  const::set:={},
  $)
local
  indeps:
description "Return a set of variables which appear in set of equations or inequations `eqn_sys` but are not in set `const`":

  # Determine independent variables
  indeps := IndependentVars(eqn_sys):

  # Convert D to Diff, otherwise indets/assignable won't recognize f(t)
  # in D(f)(t)
  convert(eqn_sys,Diff):

  # Create list of variables for which to solve
  indets(%,`assignable`) minus const minus indeps:

  return %:
end proc:

ToAnalytic := proc(
  expr,
  var,
  $)
local
  s,
  x:
description "convert expression from function of (var) to analytic representation of (var)":

  # Replace var with dummy variable
  subs(var=s, expr):
  # (Inverse) Hilbert transform dummy variable back to var
  inttrans:-invhilbert(%, s, x):
  # Combine trig functions
  combine(%,trig):
  # Undo substitution
  subs(x=var,%):
  # Create analytic representation
  I*% + expr:
  # Convert to complex exponentials
  convert(%,exp):
  # Expand and simplify
  expand(%):
  simplify(%):

  return %:
end proc:

TrigCoeff := proc (
  expr::algebraic,
  basis::function,
  exclude_vars::Or(set,list),
  $)
description "Calculate the coefficient of `basis` trigonometric function in expr after combining trigonometric functions in `expr`. `exclude_vars` will be excluded from trigonometric combination: `exclude_vars` should contain the argument of `basis` function.":

  # Combine trig functions
  combine(expr, trig):

  # Expand trig so that any sin(A+B) terms are split
  TrigExpand(%, exclude_vars):

  # Calculate coefficient of `basis`
  coeff(%, basis):

  return %:

end proc:

TrigExpand := proc(
  expr,
  argument_var::Or({name,function},Or(set,list)({name,function})),
  $)
local
  j,
  subs_expr,
  name,
  params,
  elem:
description "Expand trig functions in `expr` without expanding multiples of `argument_var`":

  subs_expr := expr:
  unassign('j'):
  for elem in argument_var do
    # Get element's name
    name := op(0, elem):
    # Get element's parameters
    params := op(elem):

    # Replace j*elem with elem__j
    map[3](map2,applyrule,j::integer*name(params) =
      %cat(name,__,j)(params), subs_expr):
    subs_expr := value(%):
  end do:

  # Expand trig so that any sin(A + B) terms are split
  subs_expr := expand(subs_expr):

  for elem in argument_var do
    # Get element's name
    name := op(0, elem):
    # Get element's parameters
    params := op(elem):

    # Undo replacement of j*elem with elem__j
    # Note: this is a very dangerous way of doing this!
    StringTools:-RegSubs(cat("(",name,")__([0-9]+)") = "\\2*\\1",
      convert(subs_expr,string)):
    subs_expr := parse(%);
  end do:

  return subs_expr:

end proc:

UnapplyFuncs := proc(
  functions::Or(set,list)({name,function}=algebraic),
  $)
local
  fcn,
  arguments,
  output:
description "Given a set of equalities with names or functions on the LHS and algebraic functionsessions on the RHS, unapply any functions on the LHS":

  output := []:
  for fcn in functions do

    if lhs(fcn) = rhs(fcn) then
      # If LHS = RHS, no point assigning; doing so for functions
      # introduces infinite recursion problems
      next:
    end if:

    # Check if LHS(fcn) is a function
    if type(lhs(fcn), function) then
      # Get arguments of fcn
      [op(lhs(fcn))]:

      # Define new names for arguments (which could themselves be functions)
      arguments := map(x -> x = UniqueName(), %):

      # Replace arguments with new names
      subs(arguments, rhs(fcn)):

      # Unapply function
      'op(0,lhs(fcn))' = unapply(%, map(rhs, arguments)):

      # Store results
      output := [op(output), %]:
    else
      # Otherwise, just append to ouput
      output := [op(output), fcn]:
    end if:
  end do:

  # If `functions` was a set, convert output to a set as well
  if type(functions, set) then
    output := convert(output, set):
  end if:

  return output:

end proc:

UniqueName := proc()
description "Return a uniquely generated name of the form _D{$num} where $num is increased by on after each call.":

  if not type(counter, integer) then
    # Initialize counter
    counter := 0:
  end if:

  counter := counter+1:
  return cat(_D,counter):
end proc:

CombineSolutions := proc(
  full_solution::Or({name,function}=algebraic,
    {set,list}({name,function}=algebraic)),
  partial_solutions::Or(set,list)({name,function}=algebraic),
  {exclude_vars::Or(set,list):={}},
  $)
description "Use `partial_solutions` to evaluate `full_solution`, possibly excluding the evaluation of `exclude_vars`":

  unassign('j'):

  # Apply `partial_solutions` to the right-hand-side of `full_solution`
  MapRhs(EvalSolutions, full_solution, partial_solutions, exclude_vars):
 
  # Calculate excluded solutions
  select((expr,arg) -> member(lhs(expr),arg), partial_solutions,
    exclude_vars):

  return '%%', '%':
  
end proc:

RemoveHom := proc(
  eqns::Or(set,list)(equation),
  hom_terms::Or(set,list)(function),
  leading_order::integer:=1,
  {independentof::Or(set,list)(name):={e}},
  $)
local
  hom_coeffs,
  solutions:
description "Remove all terms in `eqns` proportional any of the functions passed in set/list `hom_terms`. Returns a sequence of `eqns` with homogenous terms removed, and a set of relations required to remove those terms.":

  # Convert eqns to a list
  convert(eqns,list):

  # Only take rhs
  map(rhs, %):

  # Remove leading order terms from eqns
  % - TruncateExpr(%,leading_order):

  # Get coefficients of each homogenous term
  hom_coeffs := map[3](map,BasisCoeff,%,convert(hom_terms,set),'limits'=Pi):

  # Combine into one set
  `union`(op(map(convert,%,set))):

  # Remove 0
  % minus {0}:

  # If there were no homogenous terms, return
  if % = {} then
    return eqns:
  end if:

  # Set each coefficient equal to zero
  map(eqns->eqns=0,%):

  # Solve system of equation
  solutions := PDETools:-Solve(%,indets(%,'assignable') minus independentof, ':-independentof'=independentof):

  # If no solutiosn found, return
  if solutions = NULL then
    return eqns:
  end if:

  # Apply solutions to eqns
  EvalSolutions(eqns, %):

  return %:

end proc:

SolveSystem := proc(
  pdes::list({set,list}(Or(`=`, `<>`))),
  trial_functions::Or(set,list)(function=algebraic),
  orth_basis::Or(set,list)(function),
  const::Or(set,list):={},
  {exclude_vars::Or(set,list):={},
   assumptions::Or(set,list):={},
   ICs::Or(set,list):={}},
  $)
local
  sols,
  n:
description "Solve a system of partial differential equations (PDEs) perturbatively. `pdes` must be a list, with the `n`th element being a set/list of `n`-th order PDEs. `trial_functions` should be a set of equations of the form `function(args) = expression`. The equation will be solved by projecting onto an orthogonal basis `orth_basis` consisting of functions present in `trial_functions`. `solving_order` denotes which order in the perturbative parameter `PDEs` satisfies. `const` is a set of constants that should not be solved for (arbitrary constants of the problem).  `exclude_vars` are functions/variables whose values should not be substituted into the answer (though derivative of these quantities will still be evaluated). It is important to include the arguments of `orth_basis` in `exclude_vars` so terms can properly be matched. That is, if `orth_basis` contains functions that have depend on a function `f(x)`, then `f(x)` must be in `orth_basis`. Additionally, `assumptions` are any additional assumptions that should be imposed on the system. Finally, `ICs` are any initial conditions to be imposed.":

  # Begin populating solutions list with trial_functions
  sols := convert(trial_functions,list):

  # Solve equations order-by-order
  unassign('n'):
  for n from 1 to numelems(pdes) do
    # Solve this order
    SolveOrder(pdes[n], sols, orth_basis, n, const,
      ':-exclude_vars'=exclude_vars, ':-assumptions'=assumptions,
      ':-ICs'=ICs):

    # Ensure we have only one, simplified solution set
    PruneSols(%):

    # Add solutions to set and evaluate (right-hand side of) previous
    # solutions using new ones
    sols := AppendSols(sols, %, exclude_vars):
  end do:

  # Since `exclude_vars` are unevaluated in `sols`, they won't be
  # evaluated in the returned result; therefore, we should additionally
  # return them
  select((expr,arg) -> member(lhs(expr),arg), sols, exclude_vars):

  # Apply solutions to right-hand-side of `trial_functions`
  MapRhs(EvalSolutions, trial_functions, sols, exclude_vars):

  # Combine solved `trial_functions` and solved `excluded_vars`
  [op(%), op(%%)]:

  # Return evaluated trial_functions
  return %:

end proc:

TruncateExpr := proc(
  expr,
  trunc_order::integer,
  {expansion_var::name:=epsilon},
  $)
description "Truncate `expr` to order `trunc_order` in variable `expansion_var`":

  # Expand
  expand(expr):

  # Remove terms above order `trunc_order`
  algsubs(expansion_var^(trunc_order+1)=0, %):

  return %:
end proc:

UnitTests := proc()

local
  pdes,
  trial_functions,
  orth_basis,
  const,
  assumptions,
  exclude_vars,
  ICs,
  PDE,
  solving_order,
  sols,
  replacments,
  consts:

description "Run unit tests.":

# Test TruncateExpr
CodeTools:-Test(MultipleScales:-TruncateExpr(epsilon^3*F(x) + epsilon*G(x) = epsilon^2*7,
  2), epsilon*G(x) = epsilon^2*7, label="TruncateExpr Test 1"):
CodeTools:-Test(MultipleScales:-TruncateExpr(a + g*x + g^2 + F(g^5) - g^4*y, 3,
  'expansion_var'=g), a + g*x + g^2 + F(0), label="TruncateExpr Test 2"):

# Test SolveSystem using 1st order Duffing oscillator
pdes := [{y__0(t__0,t__1)+Diff(Diff(y__0(t__0,t__1),t__0),t__0) = 0},
{y__0(t__0,t__1)^3*nu+y__1(t__0,t__1)+2*Diff(Diff(y__0(t__0,t__1),t__0),t__1)+Diff(Diff
(y__1(t__0,t__1),t__0),t__0) = 0}]:

trial_functions := {y__0(t__0,t__1) =
`R__0,1`*cos(theta(t__0,t__1))+`S__0,1`*sin(theta(t__0,t__1)),
y__1(t__0,t__1) = `R__1,1`*cos(
theta(t__0,t__1))+`R__1,2`*cos(2*theta(t__0,t__1))+`R__1,3`*cos(3*theta(t__0,t__1))+`S__1,1`*sin(theta(t__0,t__1))+`S__1,2`*sin(2*theta(t__0,t__1))+
`S__1,3`*sin(3*theta(t__0,t__1))}:

orth_basis := {cos(2*theta(t__0,t__1)),
cos(3*theta(t__0,t__1)), cos(theta(t__0,t__1)), sin(2*theta(t__0,t__1)),
sin(3*theta(
t__0,t__1)), sin(theta(t__0,t__1))}:

const := {a, nu}:
assumptions := {`S__0,1` = 0, diff(theta(t__0,t__1),t__0) = 1, `R__0,1` <> 0}:
exclude_vars := {theta( t__0,t__1)}:

CodeTools:-Test(MultipleScales:-SolveSystem(convert(pdes,list), trial_functions,
  orth_basis, const, 'assumptions'=assumptions,
  'exclude_vars'=exclude_vars),
[y__0(t__0,t__1) = `R__0,1`*cos(theta(t__0,t__1)), y__1(t__0,t__1) =
`R__1,1`*cos(theta(t__0,t__1))+1/32*`R__0,1`^3*nu*cos(3*theta(t__0,t__1))+
`S__1,1`*sin(theta(t__0,t__1)), theta(t__0,t__1) =
t__0+3/8*`R__0,1`^2*nu*t__1+_C1], label="1st-Order Duffing Test"):

# Test ICs for SolveSystem using 3rd order Duffing oscillator
pdes := [{Diff(Diff(y__0(t__0,t__1,t__2,t__3),t__0),t__0)+y__0(t__0,t__1,t__2,t__3)
= 0},
{y__0(t__0,t__1,t__2,t__3)^3*nu+Diff(Diff(y__1(t__0,t__1,t__2,t__3)
,t__0),t__0)+2*Diff(Diff(y__0(t__0,t__1,t__2,t__3),t__0),t__1)+y__1(t__0,t__1,t__2,t__3)
= 0}, {3*nu*y__0(t__0,t__1,t__2,t__3)^2*y__1(t__0,t__1,t__2,
t__3)+Diff(Diff(y__2(t__0,t__1,t__2,t__3),t__0),t__0)+2*Diff(Diff(y__0(t__0,t__1,t__2,t__3),t__0),t__2)+Diff(Diff(y__0(t__0,t__1,t__2,t__3),t__1),
t__1)+2*Diff(Diff(y__1(t__0,t__1,t__2,t__3),t__0),t__1)+y__2(t__0,t__1,t__2,t__3)
= 0}, {3*nu*y__0(t__0,t__1,t__2,t__3)^2*y__2(t__0,t__1,t__2,t__3)+3
*y__0(t__0,t__1,t__2,t__3)*y__1(t__0,t__1,t__2,t__3)^2*nu+2*Diff(Diff(y__2(t__0,t__1,t__2,t__3),t__0),t__1)+Diff(Diff(y__3(t__0,t__1,t__2,t__3),t__0)
,t__0)+2*Diff(Diff(y__0(t__0,t__1,t__2,t__3),t__0),t__3)+2*Diff(Diff(y__0(t__0,t__1,t__2,t__3),t__1),t__2)+2*Diff(Diff(y__1(t__0,t__1,t__2,t__3),t__0
),t__2)+Diff(Diff(y__1(t__0,t__1,t__2,t__3),t__1),t__1)+y__3(t__0,t__1,t__2,t__3)
= 0}]:
trial_functions := {y__0(t__0,t__1,t__2,t__3) = `R__0,1`*cos(theta(t__0,t__1,
t__2,t__3))+`S__0,1`*sin(theta(t__0,t__1,t__2,t__3)),
y__1(t__0,t__1,t__2,t__3) =
`R__1,1`*cos(theta(t__0,t__1,t__2,t__3))+`R__1,2`*cos(2*theta(t__0,
t__1,t__2,t__3))+`R__1,3`*cos(3*theta(t__0,t__1,t__2,t__3))+`S__1,1`*sin(theta(t__0,t__1,t__2,t__3))+`S__1,2`*sin(2*theta(t__0,t__1,t__2,t__3))+
`S__1,3`*sin(3*theta(t__0,t__1,t__2,t__3)), y__2(t__0,t__1,t__2,t__3) =
`R__2,1`*cos(theta(t__0,t__1,t__2,t__3))+`R__2,2`*cos(2*theta(t__0,t__1,t__2,
t__3))+`R__2,3`*cos(3*theta(t__0,t__1,t__2,t__3))+`R__2,4`*cos(4*theta(t__0,t__1,t__2,t__3))+`R__2,5`*cos(5*theta(t__0,t__1,t__2,t__3))+`S__2,1`*sin(
theta(t__0,t__1,t__2,t__3))+`S__2,2`*sin(2*theta(t__0,t__1,t__2,t__3))+`S__2,3`*sin(3*theta(t__0,t__1,t__2,t__3))+`S__2,4`*sin(4*theta(t__0,t__1,t__2
,t__3))+`S__2,5`*sin(5*theta(t__0,t__1,t__2,t__3)),
y__3(t__0,t__1,t__2,t__3) =
`R__3,1`*cos(theta(t__0,t__1,t__2,t__3))+`R__3,2`*cos(2*theta(t__0,
t__1,t__2,t__3))+`R__3,3`*cos(3*theta(t__0,t__1,t__2,t__3))+`R__3,4`*cos(4*theta(t__0,t__1,t__2,t__3))+`R__3,5`*cos(5*theta(t__0,t__1,t__2,t__3))+
`R__3,6`*cos(6*theta(t__0,t__1,t__2,t__3))+`R__3,7`*cos(7*theta(t__0,t__1,t__2,t__3))+`S__3,1`*sin(theta(t__0,t__1,t__2,t__3))+`S__3,2`*sin(2*theta(
t__0,t__1,t__2,t__3))+`S__3,3`*sin(3*theta(t__0,t__1,t__2,t__3))+`S__3,4`*sin(4*theta(t__0,t__1,t__2,t__3))+`S__3,5`*sin(5*theta(t__0,t__1,t__2,t__3)
)+`S__3,6`*sin(6*theta(t__0,t__1,t__2,t__3))+`S__3,7`*sin(7*theta(t__0,t__1,t__2,t__3))}:

orth_basis := {cos(2*theta(t__0,t__1,t__2,t__3)), cos(3*theta(t__0,t__1,
t__2,t__3)), cos(4*theta(t__0,t__1,t__2,t__3)),
cos(5*theta(t__0,t__1,t__2,t__3)), cos(6*theta(t__0,t__1,t__2,t__3)),
cos(7*theta(t__0,t__1,t__2,t__3
)), cos(theta(t__0,t__1,t__2,t__3)), sin(2*theta(t__0,t__1,t__2,t__3)),
sin(3*theta(t__0,t__1,t__2,t__3)), sin(4*theta(t__0,t__1,t__2,t__3)),
sin(5*
theta(t__0,t__1,t__2,t__3)), sin(6*theta(t__0,t__1,t__2,t__3)),
sin(7*theta(t__0,t__1,t__2,t__3)), sin(theta(t__0,t__1,t__2,t__3))}:

const :={a, nu}:

assumptions := {diff(theta(t__0,t__1,t__2,t__3),t__0) = 1}:
exclude_vars := {theta(t__0,t__1,t__2,t__3)}:
ICs := {Eval(y__0(t__0,t__1,t__2,t__3),theta( t__0,t__1,t__2,t__3) = 0) = a,
Eval(y__1(t__0,t__1,t__2,t__3),theta(t__0,t__1,t__2,t__3) = 0) = 0,
Eval(y__2(t__0,t__1,t__2,t__3),theta(t__0,t__1,
t__2,t__3) = 0) = 0,
Eval(y__3(t__0,t__1,t__2,t__3),theta(t__0,t__1,t__2,t__3) = 0) = 0,
Eval(D[1](y__0)(t__0,t__1,t__2,t__3),theta(t__0,t__1,t__2,
t__3) = 0) = 0,
Eval(D[1](y__1)(t__0,t__1,t__2,t__3),theta(t__0,t__1,t__2,t__3) = 0) =
0, Eval(D[1](y__2)(t__0,t__1,t__2,t__3),theta(t__0,t__1,t__2,
t__3) = 0) = 0,
Eval(D[1](y__3)(t__0,t__1,t__2,t__3),theta(t__0,t__1,t__2,t__3) = 0) =
0, Eval(D[2](y__0)(t__0,t__1,t__2,t__3),theta(t__0,t__1,t__2,
t__3) = 0) = 0,
Eval(D[2](y__1)(t__0,t__1,t__2,t__3),theta(t__0,t__1,t__2,t__3) = 0) =
0, Eval(D[2](y__2)(t__0,t__1,t__2,t__3),theta(t__0,t__1,t__2,
t__3) = 0) = 0,
Eval(D[2](y__3)(t__0,t__1,t__2,t__3),theta(t__0,t__1,t__2,t__3) = 0) =
0, Eval(D[3](y__0)(t__0,t__1,t__2,t__3),theta(t__0,t__1,t__2,
t__3) = 0) = 0,
Eval(D[3](y__1)(t__0,t__1,t__2,t__3),theta(t__0,t__1,t__2,t__3) = 0) =
0, Eval(D[3](y__2)(t__0,t__1,t__2,t__3),theta(t__0,t__1,t__2,
t__3) = 0) = 0,
Eval(D[3](y__3)(t__0,t__1,t__2,t__3),theta(t__0,t__1,t__2,t__3) = 0) =
0, Eval(D[4](y__0)(t__0,t__1,t__2,t__3),theta(t__0,t__1,t__2,
t__3) = 0) = 0,
Eval(D[4](y__1)(t__0,t__1,t__2,t__3),theta(t__0,t__1,t__2,t__3) = 0) =
0, Eval(D[4](y__2)(t__0,t__1,t__2,t__3),theta(t__0,t__1,t__2,
t__3) = 0) = 0,
Eval(D[4](y__3)(t__0,t__1,t__2,t__3),theta(t__0,t__1,t__2,t__3) = 0) =
0}:

CodeTools:-Test(MultipleScales:-SolveSystem(convert(pdes,list), trial_functions,
  orth_basis, const, 'assumptions'=assumptions,
  'exclude_vars'=exclude_vars, 'ICs'=ICs),
[y__0(t__0,t__1,t__2,t__3) = a*cos(theta(t__0,t__1,t__2,t__3)),
y__1(t__0,t__1,t__2,t__3) =
-1/32*a^3*nu*cos(theta(t__0,t__1,t__2,t__3))+1/32*a^3*nu*
cos(3*theta(t__0,t__1,t__2,t__3)), y__2(t__0,t__1,t__2,t__3) =
23/1024*a^5*nu^2*cos(theta(t__0,t__1,t__2,t__3))-3/128*a^5*nu^2*cos(3*theta(t__0,t__1,
t__2,t__3))+1/1024*nu^2*a^5*cos(5*theta(t__0,t__1,t__2,t__3)),
y__3(t__0,t__1,t__2,t__3) =
-547/32768*a^7*nu^3*cos(theta(t__0,t__1,t__2,t__3))+297/
16384*a^7*nu^3*cos(3*theta(t__0,t__1,t__2,t__3))-3/2048*nu^3*a^7*cos(5*theta(t__0,t__1,t__2,t__3))+1/32768*nu^3*a^7*cos(7*theta(t__0,t__1,t__2,t__3))
, theta(t__0,t__1,t__2,t__3) =
t__0+3/8*a^2*nu*t__1-21/256*a^4*nu^2*t__2+81/2048*a^6*nu^3*t__3+_C1],
label="3rd-Order Duffing w/ ICs Test"):

# Test VerifySolutions using 3rd order Duffing equation
PDE := {3*nu*epsilon^3*y__0(t__0,t__1,t__2,t__3)^2*y__2(t__0,t__1,t__2,t__3)+3*y__0(t__0,t__1,t__2,t__3)*y__1(t__0,t__1,t__2,t__3)^2*epsilon^3*nu+2*Diff(
Diff(y__2(t__0,t__1,t__2,t__3),t__0),t__1)*epsilon^3+Diff(Diff(y__3(t__0,t__1,t__2,t__3),t__0),t__0)*epsilon^3+2*Diff(Diff(y__0(t__0,t__1,t__2,t__3),
t__0),t__3)*epsilon^3+2*Diff(Diff(y__0(t__0,t__1,t__2,t__3),t__1),t__2)*epsilon^3+2*Diff(Diff(y__1(t__0,t__1,t__2,t__3),t__0),t__2)*epsilon^3+Diff(
Diff(y__1(t__0,t__1,t__2,t__3),t__1),t__1)*epsilon^3+y__3(t__0,t__1,t__2,t__3)*epsilon^3+3*nu*epsilon^2*y__0(t__0,t__1,t__2,t__3)^2*y__1(t__0,t__1,
t__2,t__3)+Diff(Diff(y__2(t__0,t__1,t__2,t__3),t__0),t__0)*epsilon^2+2*Diff(Diff(y__0(t__0,t__1,t__2,t__3),t__0),t__2)*epsilon^2+Diff(Diff(y__0(t__0,
t__1,t__2,t__3),t__1),t__1)*epsilon^2+2*Diff(Diff(y__1(t__0,t__1,t__2,t__3),t__0),t__1)*epsilon^2+y__2(t__0,t__1,t__2,t__3)*epsilon^2+y__0(t__0,t__1,
t__2,t__3)^3*epsilon*nu+Diff(Diff(y__1(t__0,t__1,t__2,t__3),t__0),t__0)*epsilon+2*Diff(Diff(y__0(t__0,t__1,t__2,t__3),t__0),t__1)*epsilon+y__1(t__0,
t__1,t__2,t__3)*epsilon+Diff(Diff(y__0(t__0,t__1,t__2,t__3),t__0),t__0)+y__0(t__0,t__1,t__2,t__3)
= 0}:
solving_order := 3:
sols := [y__0(t__0,t__1,t__2,t__3) = a*cos(theta(
t__0,t__1,t__2,t__3)), y__1(t__0,t__1,t__2,t__3) =
-1/32*a^3*nu*cos(theta(t__0,t__1,t__2,t__3))+1/32*a^3*nu*cos(3*theta(t__0,t__1,t__2,t__3)),
y__2(
t__0,t__1,t__2,t__3) =
23/1024*a^5*nu^2*cos(theta(t__0,t__1,t__2,t__3))-3/128*a^5*nu^2*cos(3*theta(t__0,t__1,t__2,t__3))+1/1024*nu^2*a^5*cos(5*theta(
t__0,t__1,t__2,t__3)), y__3(t__0,t__1,t__2,t__3) =
-547/32768*a^7*nu^3*cos(theta(t__0,t__1,t__2,t__3))+297/16384*a^7*nu^3*cos(3*theta(t__0,t__1,t__2,
t__3))-3/2048*nu^3*a^7*cos(5*theta(t__0,t__1,t__2,t__3))+1/32768*nu^3*a^7*cos(7*theta(t__0,t__1,t__2,t__3)),
theta(t__0,t__1,t__2,t__3) = t__0+3/8*a^
2*nu*t__1-21/256*a^4*nu^2*t__2+81/2048*a^6*nu^3*t__3+_C1]:
replacments := {t__0 = t, t__1 = epsilon*t, t__2 = epsilon^2*t, t__3 = epsilon^3*t}:

CodeTools:-Test(MultipleScales:-VerifySolution(PDE, solving_order, sols,
replacments), NULL, testnoerror, label="VerifySolution Test"):

# Test SolveSystem with order-1 unforced Stokes Wave
pdes := [{Diff(Diff(phi__1(t__0,x,z),x),x)+Diff(Diff(phi__1(t__0,x,z),z),z) = 0,
eta__1(t__0,x)+Diff(phi__1(t__0,x,0),t__0) = 0,
D[1](eta__1)(t__0,x)-eval
(Diff(phi__1(t__0,x,t1),t1),{t1 = 0}) = 0,
limit(Diff(phi__1(t__0,x,z),z)
,z = -infinity) = 0}]:

trial_functions := {eta__1(t__0,x) = `F__1,1`()*sin(theta(t__0,x))+
  `G__1,1`()*cos(theta(t__0,x)), phi__1(t__0,x,z) =
  exp(z)*`A__1,1`()*sin(
  theta(t__0,x))+exp(z)*`B__1,1`()*cos(theta(t__0,x))}:

orth_basis := {cos(theta(t__0,x))
, sin(theta(t__0,x))}:

consts := {h, psi__p, p}:

exclude_vars := {theta(t__0,x)}:

assumptions := {`G__1,1`() = 0, diff(theta(t__0,x),t__0) = -1,
  diff(theta( t__0,x),x) = 1, `F__1,1`() <> 0, theta(t__0,x) <> 0}:

CodeTools:-Test(MultipleScales:-SolveSystem(pdes,trial_functions, orth_basis,
  consts, 'exclude_vars'=exclude_vars, 'assumptions'=assumptions),
  [eta__1(t__0,x) = -`B__1,1`()*sin(theta(t__0,x)),
    phi__1(t__0,x,z) = exp(z)*`B__1,1`()*cos(theta(t__0,x)),
    theta(t__0,x) = x-t__0+_C1], label="1st-Order Unforced Stokes Wave Test"):

# Test SolveSystem with order-2 unforced Stokes Wave
pdes :=
[{Diff(Diff(phi__1(t__0,t__1,x,z),x),x)+Diff(Diff(phi__1(t__0,t__1,x,z),z),z)
= 0, Diff(phi__1(t__0,t__1,x,0),t__0)+eta__1(t__0,t__1,x) = 0, -eval(
Diff(phi__1(t__0,t__1,x,t1),t1),{t1 = 0})+D[1](eta__1)(t__0,t__1,x) = 0,
limit(Diff(phi__1(t__0,t__1,x,z),z),z = -infinity) = 0},
{Diff(Diff(phi__2(
t__0,t__1,x,z),x),x)+Diff(Diff(phi__2(t__0,t__1,x,z),z),z) = 0,
-eval(Diff(phi__1(t__0,t__1,x,t1),t1,t1),{t1 =
0})*eta__1(t__0,t__1,x)+Diff(phi__1(
t__0,t__1,x,0),x)*D[3](eta__1)(t__0,t__1,x)-eval(Diff(phi__2(t__0,t__1,x,t1),t1),{t1
= 0})+D[1](eta__2)(t__0,t__1,x)+D[2](eta__1)(t__0,t__1,x) = 0, 1
/2*Diff(phi__1(t__0,t__1,x,0),x)^2+1/2*eval(Diff(phi__1(t__0,t__1,x,t1),t1),{t1
= 0})^2+Diff(phi__2(t__0,t__1,x,0),t__0)+Diff(phi__1(t__0,t__1,x,0),
t__1)+eta__2(t__0,t__1,x)+eval(Diff(phi__1(t__0,t__1,x,t1),t__0,t1),{t1
= 0})*eta__1(t__0,t__1,x) = 0, limit(Diff(phi__2(t__0,t__1,x,z),z),z = -
infinity) = 0}]:

trial_functions := {eta__1(t__0,t__1,x) =
`F__1,1`(t__1)*sin(theta(t__0,t__1,x))+`G__1,1`(t__1)*cos(theta(t__0,t__1,x)),
eta__2(t__0,t__1,x) = `F__2,1`
(t__1)*sin(theta(t__0,t__1,x))+`F__2,2`(t__1)*sin(2*theta(t__0,t__1,x))+`G__2,1`(t__1)*cos(theta(t__0,t__1,x))+`G__2,2`(t__1)*cos(2*theta(t__0,t__1,x
)), phi__1(t__0,t__1,x,z) =
exp(z)*`A__1,1`(t__1)*sin(theta(t__0,t__1,x))+exp(z)*`B__1,1`(t__1)*cos(theta(t__0,t__1,x)),
phi__2(t__0,t__1,x,z) = exp(
z)*`A__2,1`(t__1)*sin(theta(t__0,t__1,x))+exp(2*z)*`A__2,2`(t__1)*sin(2*theta(t__0,t__1,x))+exp(z)*`B__2,1`(t__1)*cos(theta(t__0,t__1,x))+exp(2*z)*
`B__2,2`(t__1)*cos(2*theta(t__0,t__1,x))}:

orth_basis := {cos(2*theta(t__0,t__1,x)), cos(theta(t__0,t__1,x)),
  sin(2*theta(t__0,t__1,x)), sin(theta(t__0,t__1,x))}:

const := {h, psi__p, p}:

exclude_vars := {theta(t__0,t__1,x)}:

assumptions := {`G__1,1`(t__1) = 0, diff(theta(t__0, t__1,x),t__0) = -1,
diff(theta(t__0,t__1,x),x) = 1, `F__1,1`(t__1) <> 0, theta(t__0,t__1,x)
<> 0}:

CodeTools:-Test(MultipleScales:-SolveSystem(pdes,trial_functions, orth_basis,
  const, 'exclude_vars'=exclude_vars, 'assumptions'=assumptions),
  [eta__1(t__0,t__1,x) = -_C1*sin(theta(t__0,t__1,x)),
    eta__2(t__0,t__1,x) =
    -`B__2,1`(t__1)*sin(theta(t__0,t__1,x)) +
    `A__2,1`(t__1)*cos(theta(t__0,t__1,x))-1/2*_C1^2*cos(2*theta(t__0,t__1,x)),
    phi__1(t__0,t__1,x,z) = exp(z)*_C1*cos(theta(t__0,t__1,x)),
    phi__2(t__0,t__1,x,z) =
    exp(z)*`A__2,1`(t__1)*sin(theta(t__0,t__1,x))+exp(z)*`B__2,1`(t__1)*cos(theta(t__0,t__1,x)),
    theta(t__0,t__1,x) = x-t__0+_C2], label="2nd-Order Unforced Stokes Wave Test"):

end proc:

VerifySolution := proc(
  pdes::{set,list}(Or(`=`, `<>`)),
  solving_order::integer,
  solutions::list(assignable=algebraic),
  replacements::Or(set,list)({function, name}=algebraic):={},
  {expansion_var::name:=epsilon},
  $)
local
  simplified_pdes:
description "Check if the provided `solutions` satisfy the pdes up to order `solving_order` in the perturbative variable `expansion_var` (default `e`). If `replacements` is passed, these substitutions will be made before verifying the solution.":

  # Evaluate pdes using solutions
  simplified_pdes := EvalSolutions(pdes, solutions):  

  # Make replacements
  simplified_pdes := EvalSolutions(simplified_pdes, replacements):

  # Convert to exponential for easier computations
  convert(%,exp):

  # Remove terms above order solving_order
  expand(%):
  TruncateExpr(%, solving_order, ':-expansion_var'=expansion_var):

  # Simplify expressions
  simplify(%):

  # Check if equations are TRUE
  map(evalb, %):

  # Convert to set
  convert(%,set):
 
  if(% <> {true}) then
    error cat(`False solution at `,solving_order,`th order`):
    quit:
  end if:

  return:

end proc:

end module:
