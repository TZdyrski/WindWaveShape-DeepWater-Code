#!/home/tzdyrski/bin/maple -q
#
# Solves the Stokes Wave problem using the method of multiple scales.
# Solves the irrotational Euler equations with a free surface.
#
# Written for Maple 2018
# Thomas Zdyrski (tzdyrski@ucsd.edu)
# 12 January 2018

StokesWaves := module()

export
  UnitTests,
  StokesWaves:

UnitTests := proc()

description "Run unit tests.":

# Test default StokesWaves procedure
CodeTools:-Test(StokesWaves(),
[eta(t,x) =
A*cos(x+tau(t__0,t__1,t__2))*epsilon+(-1/2*A^2*cos(x+tau(t__0,t__1,t__2))+1/2*A^2*cos(2*x+2*tau(t__0,t__1,t__2)))*epsilon^2+(1/8*A^3*cos(x+tau(t__0,t__1,t__2))-1/2*A^3*cos(2*x+2*tau(t__0,t__1,t__2))+3/8*A^3*cos(3*x+3*tau(t__0,t__1,t__2)))*epsilon^3,
phi(t,x,z) =
exp(z)*A*sin(x+tau(t__0,t__1,t__2))*epsilon-1/2*exp(z)*A^2*sin(x+tau(t__0,t__1,t__2))*epsilon^2,
tau(t__0,t__1,t__2) = -1/2*A^2*t__2-t__0],
label="Default StokesWaves Procedure Test"):

# Test 2nd-order StokesWaves procedure
CodeTools:-Test(StokesWaves(2),
[eta(t,x) =
A*cos(x+tau(t__0,t__1))*epsilon+(-1/2*A^2*cos(x+tau(t__0,t__1))+1/2*A^2*cos(2*x+2*tau(t__0,t__1)))*epsilon^2,
phi(t,x,z) =
exp(z)*A*sin(x+tau(t__0,t__1))*epsilon-1/2*exp(z)*A^2*sin(x+tau(t__0,t__1))*epsilon^2,
tau(t__0,t__1) = -t__0],
label="2nd-Order StokesWaves Procedure Test"):

end proc:

StokesWaves := proc(
  e_order::integer:=3, # highest order in epsilon to keep (leading order is e_order 1)
  {leading_order_eqs::integer:=1, # Leading order of perturbation expansion for dependent variable
   t_num::integer:=e_order-leading_order_eqs+1, # number of time scales to implement
   bot_depth::algebraic:=-infinity, # z-coordinate, measured from z=0 at surface (+z upwards) of the bottom; can be +/-infinity
   press::truefalse:=false,  # if true, apply pressure forcing to the surface as P(tau) = e*p*eta(tau + psi__p); if false, set P(tau) = 0. Here, tau=x-c__0*t[0]-c__1*t[1]-...
   eps_def::{"amplitude","fundamental","height",""}:="amplitude"}, # Choose the definition of the small parameter epsilon: if "amplitude", the epsilon is defined such that the amplitude at the crest is epsilon; if "fundamental", then epsilon is the coefficient of the first harmonic sin(x-tau); if "height" then epsilon is defined to be the height, that is the distance from crest to trough, if empty, no explicit definition is made and the various homogenous terms are left arbitrary
   harmonic_num::integer:=e_order-leading_order_eqs+1, # Number of harmonics to consider when solving equations and Fourier-expanding
  $)
local
  INCOMP,
  BOT_BC,
  KIN_BC,
  DYN_BC,
  PDEs,
  solve_eqns,
  phi_fourier,
  eta_fourier,
  FourierDecomp,
  KIN_BC_Harmonics,
  DYN_BC_Harmonics,
  ts,
  constraints,
  trial_functions,
  multiplier,
  j,
  orth_basis,
  tsZero,
  ICs,
  const,
  exclude_vars,
  assumptions,
  ind_vars,
  leading_order_terms:

# Load packages
read("MultipleScales.mpl"):


unassign('j'):

# Define our system of equations
INCOMP := diff(phi(t,x,z),x,x) + diff(phi(t,x,z),z,z) = 0:
BOT_BC := eval(diff(phi(t,x,z),z),z=bot_depth) = 0:
KIN_BC := diff(eta(t,x),t) + diff(eta(t,x),x)*diff(phi(t,x,z),x) -
  diff(phi(t,x,z),z):
DYN_BC := P(t,x) + eta(t,x) + diff(phi(t,x,z),t) +
  1/2*(diff(phi(t,x,z),x)^2 + diff(phi(t,x,z),z)^2):

# Define form of pressure forcing
if not press then
  DYN_BC := eval(DYN_BC, P=0):
end if:

# Evaluate at the surface
KIN_BC := eval(convert(taylor(KIN_BC,z=0,e_order+1),polynom),z=eta(t,x))=0:
DYN_BC := eval(convert(taylor(DYN_BC,z=0,e_order+1),polynom),z=eta(t,x))=0:

PDEs := [INCOMP, BOT_BC, KIN_BC, DYN_BC]:

# Generate Fourier decomposition for phi
add(exp(j*z)*(cat(`phi__k`,j,`S`)(t)*sin(j*x) +
  cat(`phi__k`,j,`C`)(t)*cos(j*x)),j=1..harmonic_num)+`phi__k0`(t)*x:

# Remove current
eval(%, `phi__k0`=0):

phi_fourier := %:
phi = unapply(%, t,x,z):
FourierDecomp := {%}:

# Generate Fourier decomposition for eta
add((cat(`eta__k`,j,`S`)(t)*sin(j*x) +
  cat(`eta__k`,j,`C`)(t)*cos(j*x)),j=1..harmonic_num)+`eta__k0`(t):
eta_fourier := %:
eta = unapply(%, t,x):
FourierDecomp := FourierDecomp union {%}:

# Insert into KIN_BC and DYN_BC
eval([KIN_BC,DYN_BC], FourierDecomp):
KIN_BC, DYN_BC := op(%):

# Collect different harmonics
KIN_BC_Harmonics := []:
DYN_BC_Harmonics := []:

# Collect constant (k=0) terms
map(MultipleScales:-BasisCoeff, KIN_BC, 1, x, 'limits'=Pi,
  'regulate'=false):
KIN_BC_Harmonics := [op(KIN_BC_Harmonics), %]:

map(MultipleScales:-BasisCoeff, DYN_BC, 1, x, 'limits'=Pi,
  'regulate'=false):
DYN_BC_Harmonics := [op(DYN_BC_Harmonics), %]:

unassign('j'):
for j from 1 to harmonic_num do
  # Collect sine terms
  map(MultipleScales:-BasisCoeff, KIN_BC, sin(j*x), 'limits'=Pi,
  'regulate'=false):
  KIN_BC_Harmonics := [op(KIN_BC_Harmonics), %]:

  map(MultipleScales:-BasisCoeff, DYN_BC, sin(j*x), 'limits'=Pi,
  'regulate'=false):
  DYN_BC_Harmonics := [op(DYN_BC_Harmonics), %]:

  # Collect cosine terms
  map(MultipleScales:-BasisCoeff, KIN_BC, cos(j*x), 'limits'=Pi,
  'regulate'=false):
  KIN_BC_Harmonics := [op(KIN_BC_Harmonics), %]:

  map(MultipleScales:-BasisCoeff, DYN_BC, cos(j*x), 'limits'=Pi,
  'regulate'=false):
  DYN_BC_Harmonics := [op(DYN_BC_Harmonics), %]:

end do:

KIN_BC := KIN_BC_Harmonics:
DYN_BC := DYN_BC_Harmonics:

# Re-generate set of PDEs
PDEs := [op([1..2],PDEs), op(KIN_BC), op(DYN_BC)]:
solve_eqns := 3..numelems(PDEs):

# Generate time scales
ts := op(MultipleScales:-IndName(
  MultipleScales:-IndGen(t, t_num))):

# Create constraints (c__0 will have solutions {-1,1})
unassign('i'):
constraints := {`ES__1,1` = 0, `EC__1,1` <> 0,
  diff(tau(ts),t__0) = -1}:

# Define trial functions
unassign('l', 'multiplier'):
trial_functions := {}:
multiplier:=0:
for j from leading_order_eqs to e_order do
  multiplier := multiplier + 1:
  if bot_depth <> -infinity then
    add(cosh(l*(z-bot_depth))*cat(`A__`,j,`,`,l)*
      sin(l*(x+tau(ts))), l=1..multiplier) +
    add(cosh(l*(z-bot_depth))*cat(`B__`,j,`,`,l)*
      cos(l*(x+tau(ts))), l=1..multiplier):
  else
    add(exp(l*z)*cat(`PS__`,j,`,`,l)*sin(l*(x+tau(ts))),
      l=1..multiplier)+
    add(exp(l*z)*cat(`PC__`,j,`,`,l)*cos(l*(x+tau(ts))),
      l=1..multiplier):
  end if:
  convert(%,expsincos):
  trial_functions := trial_functions union {cat(phi__,j)(ts,x,z) = %}:

  add(cat(`ES__`,j,`,`,l)*sin(l*(x+tau(ts))), l=1..multiplier)+
    add(cat(`EC__`,j,`,`,l)*cos(l*(x+tau(ts))), l=1..multiplier):
  convert(%,expsincos):
  trial_functions := trial_functions union {cat(eta__,j)(ts,x) = %}:
end do:
# Add steady-state conditions
trial_functions := trial_functions union {'eta__0'(ts,x) = 0,
  'phi__0'(ts,x,z) = 0}:

orth_basis := {}:
multiplier:=0:
# Generate orthogonal basis
for j from leading_order_eqs to e_order do
  multiplier := multiplier + 1:
  orth_basis := orth_basis union
    {seq(cos(l*tau(ts)),l=1..multiplier),
     seq(sin(l*tau(ts)),l=1..multiplier)}:
end do:

# Generate initial conditions
tsZero := seq(0,j=0..t_num-1):
ICs := {}:
for j from leading_order_eqs to e_order do
  if eps_def = "amplitude" then
    # Use epsilon = ak with a the amplitude at the origin
    ICs := ICs union {cat(eta__,j)(tsZero,0) = 0}:
  elif eps_def = "fundamental" then
    # Use epsilon = ak with a the coefficient of cos(x+tau)
    ICs := ICs union {%coeff(cat(eta__,j)(ts,x),cos(x+tau(ts)))=0}:
  elif eps_def = "height" then
    # Use epsilon = ak with a the half-height
    ICs := ICs union {cat(eta__,j)(tsZero,0) - cat(eta__,j)(tsZero,Pi) = 0}:
  end if:

  # Put crest at origin (x-slope zero)
  ICs := ICs union {D[t_num+1](cat(eta__,j))(tsZero,0)=0}:
end do:

# Change leading order behavior
j := leading_order_eqs:
if eps_def = "amplitude" then
  # Change leading order IC for a the amplitude at the origin
  ICs := ICs minus {cat(eta__,j)(tsZero,0) = 0} union
    {cat(eta__,j)(tsZero,0) = A}:
elif eps_def = "fundamental" then
  # Change leading order IC for a the coefficent of cos(x+tau)
  ICs := ICs minus {%coeff(cat(eta__,j)(ts,x),cos(x+tau(ts)))=0}
    union {%coeff(cat(eta__,j)(ts,x),cos(x+tau(ts)))=A}:
elif eps_def = "height" then
  # Change leading order IC for a the half-height
  ICs := ICs minus {cat(eta__,j)(tsZero,0) - cat(eta__,j)(tsZero,Pi) = 0}
    union {cat(eta__,j)(tsZero,0) - cat(eta__,j)(tsZero,Pi) = 2*A}:
end if:

# Add IC for tau
ICs := ICs union {tau(tsZero) = 0}:

# Specify constants (including leading amplitude)
const := {p, psi__p, A}:
exclude_vars := {tau(ts)}:
ind_vars := {x, z}:

assumptions := {A::positive}:

trial_functions := {phi__1(ts,x,z) = exp(-z)*(A11(ts)*cos(x) +
B11(ts)*sin(x)), phi__2(ts,x,z) =
exp(-z)*(A21(ts)*cos(x)+B21(ts)*sin(x))+exp(-2*z)*(A22(ts)*cos(2*x) +
B22(ts)*sin(2*x)), eta__1(ts,x) =
a11(ts)*cos(x)+b11(ts)*sin(x),eta__2(ts,x)=a21(ts)*cos(x)+b21(ts)*sin(x)+a22(ts)*cos(2*x)+b22(ts)*sin(2*x)}:

orth_basis := {cos(x),sin(x),cos(2*x),sin(2*x)}:
unassign('j'):
leading_order_terms :=
{seq([cat(`phi__k`,j,`S`),1], j=1..harmonic_num),
  seq([cat(`phi__k`,j,`C`),1], j=1..harmonic_num),
  seq([cat(`eta__k`,j,`S`),1], j=1..harmonic_num),
  seq([cat(`eta__k`,j,`C`),1], j=1..harmonic_num),
  [`phi__k0`,1],[`eta__k0`,1]}:

ICs:={}:

PDEs := [op([3..],PDEs)]:

# Solve equations
MultipleScales:-CompleteSystem(PDEs, e_order,
  trial_functions, orth_basis, ':-scales'=t,
  ':-leading_order_eqs'=leading_order_eqs, ':-const'=const,
  'constraints'=constraints, 'exclude_vars'=exclude_vars, 'ICs'=ICs,
  ':-assumptions'=assumptions, ':-ind_vars'=ind_vars,
  ':-leading_order_terms'=leading_order_terms):

[phi(t,x,z) = eval(phi_fourier, %), eta(t,x) =
eval(eta_fourier,%)];

return %:

end proc:

end module:

interface(ansi=true, errorbreak=2):

StokesWaves:-StokesWaves(2);
