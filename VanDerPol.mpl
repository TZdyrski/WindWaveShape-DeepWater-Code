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
-2*cos(theta(t__0,t__1,t__2,t__3,t__4,t__5))+1/12*(-3*nu^2*sin(theta(t__0,t__1,t__2,t__3,t__4,t__5))+3*nu^2*sin(3*theta(t__0,t__1,t__2,t__3,
t__4,t__5))+32*sin(theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__2,3`)/nu*epsilon+1/14112*(-331776*`R__5,7`*sin(theta(t__0,t__1,t__2,t__3,t__4,t__5))+735
*nu^5*cos(5*theta(t__0,t__1,t__2,t__3,t__4,t__5))+14112*cos(3*theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__2,3`*nu^3-4704*cos(theta(t__0,t__1,t__2,t__3,
t__4,t__5))*`R__2,3`*nu^3+25088*cos(theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__2,3`^2*nu)/nu^3*epsilon^2+1/112896*(-490*nu^7*sin(5*theta(t__0,t__1,
t__2,t__3,t__4,t__5))-1372*nu^7*sin(7*theta(t__0,t__1,t__2,t__3,t__4,t__5))-1323*nu^7*sin(3*theta(t__0,t__1,t__2,t__3,t__4,t__5))-39200*`R__2,3`*nu^5
*sin(5*theta(t__0,t__1,t__2,t__3,t__4,t__5))-225792*`R__2,3`^2*nu^3*sin(3*theta(t__0,t__1,t__2,t__3,t__4,t__5))+112896*nu^4*sin(theta(t__0,t__1,t__2,
t__3,t__4,t__5))*`S__3,1`-995328*nu^2*`R__5,7`*cos(3*theta(t__0,t__1,t__2,t__3,t__4,t__5))+331776*`R__5,7`*cos(theta(t__0,t__1,t__2,t__3,t__4,t__5))*
nu^2-3538944*cos(theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__2,3`*`R__5,7`)/nu^4*epsilon^3+1/3982970880*(-331914240*cos(3*theta(t__0,t__1,t__2,t__3,
t__4,t__5))*`R__2,3`^2*nu^6-4609920000*cos(5*theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__2,3`^2*nu^6+12192768000*nu^5*`R__5,7`*sin(5*theta(t__0,t__1,
t__2,t__3,t__4,t__5))-451772160*cos(7*theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__2,3`*nu^8-186701760*cos(3*theta(t__0,t__1,t__2,t__3,t__4,t__5))*
`R__2,3`*nu^8-115248000*cos(5*theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__2,3`*nu^8+110638080*cos(theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__2,3`^2*nu^6
-497871360*cos(theta(t__0,t__1,t__2,t__3,t__4,t__5))*`S__3,1`*nu^7-1180139520*cos(theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__2,3`^3*nu^4+10621255680*
sin(theta(t__0,t__1,t__2,t__3,t__4,t__5))*nu^5*`R__5,3`-4389396480*sin(theta(t__0,t__1,t__2,t__3,t__4,t__5))*nu^5*`R__5,7`+3147038720*cos(theta(t__0,
t__1,t__2,t__3,t__4,t__5))*`R__2,3`^4*nu^2+140460687360*`R__2,3`*`R__5,7`*nu^3*sin(3*theta(t__0,t__1,t__2,t__3,t__4,t__5))+5310627840*cos(theta(t__0,
t__1,t__2,t__3,t__4,t__5))*`R__2,3`*`S__3,1`*nu^5-15606743040*sin(theta(t__0,t__1,t__2,t__3,t__4,t__5))*nu^3*`R__5,7`*`R__2,3`-665887703040*sin(theta
(t__0,t__1,t__2,t__3,t__4,t__5))*nu*`R__5,7`*`R__2,3`^2-7311045*nu^10*cos(7*theta(t__0,t__1,t__2,t__3,t__4,t__5))-11863341*nu^10*cos(9*theta(t__0,
t__1,t__2,t__3,t__4,t__5))-4537890*nu^10*cos(3*theta(t__0,t__1,t__2,t__3,t__4,t__5))-15846600*nu^10*cos(5*theta(t__0,t__1,t__2,t__3,t__4,t__5))+
1620675*cos(theta(t__0,t__1,t__2,t__3,t__4,t__5))*nu^10+550376570880*cos(theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__5,7`^2+1493614080*cos(3*theta(t__0
,t__1,t__2,t__3,t__4,t__5))*`S__3,1`*nu^7-9441116160*cos(3*theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__2,3`^3*nu^4)/nu^6*epsilon^4+1/159318835200*(-\
238978252800*nu^5*`R__2,3`*`S__3,1`*sin(3*theta(t__0,t__1,t__2,t__3,t__4,t__5))+3251404800000*cos(5*theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__2,3`*
`R__5,7`*nu^3+159318835200*cos(3*theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__5,3`*nu^5+203028560*nu^10*sin(7*theta(t__0,t__1,t__2,t__3,t__4,t__5))+
75931625*nu^10*sin(5*theta(t__0,t__1,t__2,t__3,t__4,t__5))-156125025*nu^10*sin(3*theta(t__0,t__1,t__2,t__3,t__4,t__5))+100870812*nu^10*sin(9*theta(
t__0,t__1,t__2,t__3,t__4,t__5))+119562597*nu^10*sin(11*theta(t__0,t__1,t__2,t__3,t__4,t__5))-20744640000*nu^7*`S__3,1`*sin(5*theta(t__0,t__1,t__2,
t__3,t__4,t__5))+393379840000*nu^4*`R__2,3`^3*sin(5*theta(t__0,t__1,t__2,t__3,t__4,t__5))+53106278400*nu^4*`R__2,3`^3*sin(3*theta(t__0,t__1,t__2,t__3
,t__4,t__5))+19976320000*nu^6*`R__2,3`^2*sin(5*theta(t__0,t__1,t__2,t__3,t__4,t__5))+84330803200*nu^6*`R__2,3`^2*sin(7*theta(t__0,t__1,t__2,t__3,t__4
,t__5))+14936140800*nu^6*`R__2,3`^2*sin(3*theta(t__0,t__1,t__2,t__3,t__4,t__5))+726062400*nu^8*`R__2,3`*sin(3*theta(t__0,t__1,t__2,t__3,t__4,t__5))+
159318835200*nu^5*`R__5,7`*cos(7*theta(t__0,t__1,t__2,t__3,t__4,t__5))+40642560000*nu^5*`R__5,7`*cos(5*theta(t__0,t__1,t__2,t__3,t__4,t__5))+
2729456800*nu^8*`R__2,3`*sin(7*theta(t__0,t__1,t__2,t__3,t__4,t__5))+5694403680*nu^8*`R__2,3`*sin(9*theta(t__0,t__1,t__2,t__3,t__4,t__5))+4225760000*
nu^8*`R__2,3`*sin(5*theta(t__0,t__1,t__2,t__3,t__4,t__5))+159318835200*sin(theta(t__0,t__1,t__2,t__3,t__4,t__5))*nu^5*`S__5,1`+159318835200*nu^5*cos(
theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__5,1`-24766945689600*sin(3*theta(t__0,t__1,t__2,t__3,t__4,t__5))*`R__5,7`^2+236027904000*nu^2*`R__2,3`^4*sin
(3*theta(t__0,t__1,t__2,t__3,t__4,t__5)))/nu^5*epsilon^5,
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
