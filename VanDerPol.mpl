#!/home/tzdyrski/bin/maple -q
#
# Solves the Van der Pol oscillator using the method of multiple scales.
#
# Written for Maple 2017
# Thomas Zdyrski (tzdyrski@ucsd.edu)
# 20 March 2018

VanDerPol := module()

export
  UnitTests,
  VanDerPol:

UnitTests := proc()

description "Run unit tests.":

# Test default VanDerPol procedure
CodeTools:-Test(VanDerPol(),
[y(t) =
-2*cos(theta(t__0,t__1))+(`R__1,1`*cos(theta(t__0,t__1))+`S__1,1`*sin(theta(t__0,t__1))+1/4*nu*sin(3*theta(t__0,t__1)))*epsilon,
theta(t__0,
t__1) = t__0+_C1],
label="Default VanDerPol Procedure Test"):

# Test 3rd-order VanDerPol procedure
CodeTools:-Test(VanDerPol(3),
[y(t) =
-2*cos(theta(t__0,t__1,t__2,t__3))+1/12*(-3*nu^2*sin(theta(t__0,t__1,t__2,t__3))+3*nu^2*sin(3*theta(t__0,t__1,t__2,t__3))+32*sin(theta(t__0,t__1,t__2,t__3))*`R__2,3`)/nu*epsilon+1/288*(288*`S__2,1`*sin(theta(t__0,t__1,t__2,t__3))*nu^2+15*nu^4*cos(5*theta(t__0,t__1,t__2,t__3))+288*cos(3*theta(t__0,t__1,t__2,t__3))*`R__2,3`*nu^2-96*cos(theta(t__0,t__1,t__2,t__3))*`R__2,3`*nu^2+512*cos(theta(t__0,t__1,t__2,t__3))*`R__2,3`^2)/nu^2*epsilon^2+1/2304*(-28*nu^4*sin(7*theta(t__0,t__1,t__2,t__3))-10*sin(5*theta(t__0,t__1,t__2,t__3))*nu^4-27*nu^4*sin(3*theta(t__0,t__1,t__2,t__3))-800*`R__2,3`*nu^2*sin(5*theta(t__0,t__1,t__2,t__3))-4608*`R__2,3`^2*sin(3*theta(t__0,t__1,t__2,t__3))+2304*sin(theta(t__0,t__1,t__2,t__3))*`S__3,1`*nu+864*`S__2,1`*nu^2*cos(3*theta(t__0,t__1,t__2,t__3))+2304*cos(theta(t__0,t__1,t__2,t__3))*nu*`R__3,1`)/nu*epsilon^3,
theta(t__0,t__1,t__2,t__3) = t__0-1/16*nu^2*t__2+_C1],
label="3rd-Order VanDerPol Procedure Test"):

# Test 5th-order VanDerPol procedure

CodeTools:-Test(VanDerPol(5),
[y(t) =
-2*cos(theta(t__0,t__1,t__2,t__3,t__4,t__5))+1/12*(-3*nu^2*sin(theta(t__0,t__1,t__2,t__3,t__4,t__5))+3*nu^2*sin(3*theta(t__0,t__1,t__2,t__3,t__4,t__5))+32*sin(theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__2,3`)/nu*epsilon+1/288*(288*`S__2,1`*sin(theta(t__0,t__1,t__2,t__3,t__4,t__5))*nu^2+15*nu^4*cos(5*theta(t__0,t__1,t__2,t__3,t__4,t__5))+288*cos(3*theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__2,3`*nu^2-96*cos(theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__2,3`*nu^2+512*cos(theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__2,3`^2)/nu^2*epsilon^2+1/2304*(-10*nu^4*sin(5*theta(t__0,t__1,t__2,t__3,t__4,t__5))-28*nu^4*sin(7*theta(t__0,t__1,t__2,t__3,t__4,t__5))-27*nu^4*sin(3*theta(t__0,t__1,t__2,t__3,t__4,t__5))-800*`R__2,3`*nu^2*sin(5*theta(t__0,t__1,t__2,t__3,t__4,t__5))-4608*sin(3*theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__2,3`^2+2304*sin(theta(t__0,t__1,t__2,t__3,t__4,t__5))*`S__3,1`*nu+864*`S__2,1`*nu^2*cos(3*theta(t__0,t__1,t__2,t__3,t__4,t__5))-288*`S__2,1`*cos(theta(t__0,t__1,t__2,t__3,t__4,t__5))*nu^2+3072*cos(theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__2,3`*`S__2,1`)/nu*epsilon^3+1/1658880*(276480*nu^4*sin(theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__2,3`*`S__2,1`+11796480*nu^2*sin(theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__2,3`^2*`S__2,1`+2211840*cos(theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__2,3`*`S__3,1`*nu^3-2488320*`R__2,3`*`S__2,1`*nu^4*sin(3*theta(t__0,t__1,t__2,t__3,t__4,t__5))-138240*cos(3*theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__2,3`^2*nu^4-1920000*cos(5*theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__2,3`^2*nu^4-188160*cos(7*theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__2,3`*nu^6-77760*cos(3*theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__2,3`*nu^6-48000*cos(5*theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__2,3`*nu^6+77760*nu^6*sin(theta(t__0,t__1,t__2,t__3,t__4,t__5))*`S__2,1`+46080*cos(theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__2,3`^2*nu^4+414720*cos(theta(t__0,t__1,t__2,t__3,t__4,t__5))*`S__2,1`^2*nu^4-207360*cos(theta(t__0,t__1,t__2,
t__3,t__4,t__5))*`S__3,1`*nu^5-491520*cos(theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__2,3`^3*nu^2+4423680*nu^3*sin(theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__5,3`+675*cos(theta(t__0,t__1,t__2,t__3,t__4,t__5))*nu^8-3045*nu^8*cos(7*theta(t__0,t__1,t__2,t__3,t__4,t__5))-4941*nu^8*cos(9*theta(t__0,t__1,t__2,t__3,t__4,t__5))-1890*nu^8*cos(3*theta(t__0,t__1,t__2,t__3,t__4,t__5))-6600*nu^8*cos(5*theta(t__0,t__1,t__2,t__3,t__4,t__5))-216000*nu^6*`S__2,1`*sin(5*theta(t__0,t__1,t__2,t__3,t__4,t__5))+622080*cos(3*theta(t__0,t__1,t__2,t__3,t__4,t__5))*`S__3,1`*nu^5-3932160*cos(3*theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__2,3`^3*nu^2+1310720*cos(theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__2,3`^4)/nu^4*epsilon^4+1/66355200*(-99532800*`R__2,3`*`S__3,1`*nu^3*sin(3*theta(t__0,t__1,t__2,t__3,t__4,t__5))-57600000*cos(5*theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__2,3`*`S__2,1`*nu^4-18662400*`S__2,1`^2*nu^4*sin(3*theta(t__0,t__1,t__2,t__3,t__4,t__5))+66355200*cos(3*theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__5,3`*nu^3+163840000*`R__2,3`^3*nu^2*sin(5*theta(t__0,t__1,t__2,t__3,t__4,t__5))+22118400*`R__2,3`^3*nu^2*sin(3*theta(t__0,t__1,t__2,t__3,t__4,t__5))-8640000*`S__3,1`*nu^5*sin(5*theta(t__0,t__1,t__2,t__3,t__4,t__5))+8320000*`R__2,3`^2*nu^4*sin(5*theta(t__0,t__1,t__2,t__3,t__4,t__5))+35123200*`R__2,3`^2*nu^4*sin(7*theta(t__0,t__1,t__2,t__3,t__4,t__5))+6220800*`R__2,3`^2*nu^4*sin(3*theta(t__0,t__1,t__2,t__3,t__4,t__5))-2822400*nu^6*`S__2,1`*cos(7*theta(t__0,t__1,t__2,t__3,t__4,t__5))-720000*nu^6*`S__2,1`*cos(5*theta(t__0,t__1,t__2,t__3,t__4,t__5))+2371680*`R__2,3`*nu^6*sin(9*theta(t__0,t__1,t__2,t__3,t__4,t__5))+1136800*`R__2,3`*nu^6*sin(7*theta(t__0,t__1,t__2,t__3,t__4,t__5))+1760000*`R__2,3`*nu^6*sin(5*theta(t__0,t__1,t__2,t__3,t__4,t__5))+302400*`R__2,3`*nu^6*sin(3*theta(t__0,t__1,t__2,t__3,t__4,t__5))-65025*nu^8*sin(3*theta(t__0,t__1,t__2,t__3,t__4,t__5))+42012*nu^8*sin(9*theta(t__0,t__1,t__2,t__3,t__4,t__5))+49797*nu^8*sin(11*theta(t__0,t__1,t__2,t__3,t__4,t__5))+84560*nu^8*sin(7*theta(t__0,t__1,t__2,t__3,t__4,t__5))+31625*nu^8*sin(5*theta(t__0,t__1,t__2,t__3,t__4,t__5))+98304000*sin(3*theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__2,3`^4+66355200*sin(theta(t__0,t__1,t__2,t__3,t__4,t__5))*nu^3*`S__5,1`+66355200*nu^3*cos(theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__5,1`)/nu^3*epsilon^5,
theta(t__0,t__1,t__2,t__3,t__4,t__5) =
t__0-1/16*nu^2*t__2+17/3072*nu^4*t__4+_C1],
label="5th-Order VanDerPol Procedure Test"):

end proc:



VanDerPol := proc(
  e_order::integer:=1, # highest order in epsilon to keep (leading order is e_order 1)
  {leading_order::integer:=0, # Leading order of perturbation expansion for dependent variable
   t_num::integer:=e_order-leading_order}, # number of time scales to implement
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
  assumptions:



# Load packages
read("MultipleScales.mpl"):

interface(ansi=true, errorbreak=2):

# Define our system of equations
PDEs := {diff(y(t),t,t) -epsilon*nu*(1-y(t)^2)*diff(y(t),t)+ y(t) = 0}:

# Generate time scales
ts := op(MultipleScales:-IndName(
  MultipleScales:-IndGen({t}, e_order-leading_order))):

# Create constraints
constraints := {`R__0,1` <> 0, `S__0,1` = 0, D[1](theta)(ts) = 1}:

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
  ICs := ICs union {cat(y__,j)(tsZero) = 0}:
  # Initial velocities (with respect to each timescale)
  for l from 0 to t_num do
    ICs := ICs union {D[l+1](cat(y__,j))(tsZero)=0}:
  end do:
end do:
# Change leading order IC
ICs := ICs minus {cat(y__,leading_order)(tsZero)=0} union
  {cat(y__,leading_order)(tsZero) = a}:
ICs := {}:

const := {nu,a, ts}:
exclude_vars := {theta(ts)}:

assumptions := {a::positive, nu::positive}:

# Solve equations
MultipleScales:-CompleteSystem(PDEs, e_order,
  trial_functions, orth_basis, {t}, ':-leading_order'=leading_order,
  ':-const'=const, 'constraints'=constraints,
  'exclude_vars'=exclude_vars, 'ICs'=ICs,
 ':-assumptions'=assumptions):

return %:

end proc:

end module:

VanDerPol:-VanDerPol(2);
