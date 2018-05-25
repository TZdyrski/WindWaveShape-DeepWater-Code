#!/home/tzdyrski/bin/maple -q
#
# Solves the Van der Pol oscillator using the method of multiple scales.
#
# Written for Maple 2018
# Thomas Zdyrski (tzdyrski@ucsd.edu)
# 14 April 2018

#with(Physics):
#
#Setup(mathematicalnotation=true,
#  dimension=4,
#  metric=`+++-`,
#  spaceindices=lowercaselatin,quiet):
#
## Define our system of equations
#Coordinates(X=cartesian,quiet):
#
## Define Gamma
##Gamma := unapply(1/sqrt(1-u(X)^2),X):
#
## Define other functions
#{U[~mu] = Gamma(X)*Vector([u(X),0,0,1]),
#A[~mu]=[0,0,0,AA/ee*(n(X) + epsilon*d1*d2*diff(n(X),x1,x1))]}:
#Define(op(%)):
#
## AA:=4*Pi*ee^2*d1*d2/kappa/(d1+d2):
#
## Define F after A is defined (since it involves derivatives)
#F[mu,nu]=d_[mu](A[nu]) - d_[nu](A[mu]):
#Define(%):
#
#Proj[mu,nu]=g_[mu,nu]+U[mu].U[nu]:
#Define(%):
#
#
##{J[~mu]=-ee*n(X)*U[~mu],
##T[~mu,~nu]=(e(X) + P(X))*U[~mu]*U[~nu] + P(X)*g_[~mu,~nu]}:
#{J[~mu]=-ee*n(X)*U[~mu] - epsilon*sigma_Q*Proj[~mu,~nu].(d_[nu]((chempot(X)/temp(X)))
#  - F[nu,rho].U[~rho]),
#T[~mu,~nu]=(e(X) + P(X))*U[~mu]*U[~nu] + P(X)*g_[~mu,~nu] -
#  epsilon*eta.Proj[~mu,~rho].Proj[~nu,~sigma].(d_[rho](U[sigma]) +
#  d_[sigma](U[rho]) -2/d*g_[rho,sigma].d_[alpha](U[~alpha])) -
#  epsilon*zeta*Proj[~mu,~nu].d_[alpha](U[~alpha])}:
#Define(op(%)):
#
## Define equations
#PDEs := [
#d_[mu](J[~mu])=0,
#d_[mu](T[~0,~mu]) = F[~0,~mu].J[mu],
#d_[mu](T[~i,~mu]) = F[~i,~mu].J[mu]
#]:
#
#PDEs := SumOverRepeatedIndices(%):
#
## Re-write momentum equation using energy equation
#eval(PDEs[3], ~i=1):
#Expand(% - u(X)*PDEs[2]):
#
## Re-combine into PDE system
#PDEs := [op([1..2],PDEs),%]:
#alias('X'=X):
#
## Make u, n, P, e, Gamma, chempot, and temp independent of x2, x3
#Gamma := unapply(GGamma(x1,x4),X):
#u := unapply(uu(x1,x4),X):
#n := unapply(nn(x1,x4),X):
#P := unapply(PP(x1,x4),X):
#e := unapply(EE(x1,x4),X):
#chempot := unapply(Chempot(x1,x4),X):
#temp := unapply(Temp(x1,x4),X):
#PDEs := PDEs:
#unassign('Gamma','u','n','P','e','chempot','temp'):
#
## Replace temporary names
#PDEs :=
#subs({GGamma=Gamma,uu=u,nn=n,PP=P,EE=e,Chempot=chempot,Temp=temp},%):
#
#print(PDEs):
#lprint(PDEs):
#quit:

Graphene := module()

export
  UnitTests,
  Graphene:

UnitTests := proc()
#local
#  PhysicsProcTest,
#  MetricBugTest:

description "Run unit tests.":

## Test bug fixes
#PhysicsProcTest := proc()
#  # Should return x1
#  # Without bug fix, returns X[1]
#  uses Physics:
#
#  Coordinates(X,quiet):
#
#  return X[1]:
#end proc:
#
#CodeTools:-Test(
#  PhysicsProcTest(),
#  x1,
#  label="Physics inside proc Bug Fix Test"):
#
#MetricBugTest :=  proc()
#  # Should return -diff(n(X),x1)*u(X),
#  # Without bug fix, returns -diff(n(X),x1)*u(X)-2*diff(n(X),x4)
#  uses Physics:
#
#  Setup(metric=`+++-`,quiet):
#
#  # Define our system of equations
#  Coordinates(Y, quiet):
#
#  # Define tensors
#  {U[~mu] = [u(X),0,0,1],
#  A[~mu]=[0,0,0,n(X)]}:
#  Define(op(%), quiet):
#
#  F[mu,nu]=d_[mu](A[nu]) - d_[nu](A[mu]):
#  Define(%, quiet):
#
#  # Multiply tensors
#  TensorArray(F[~0,~mu].U[mu]):
#
#  return %:
#end proc:
#
#CodeTools:-Test(
#  MetricBugTest(),
#  -diff(n(X),x1)*u(X),
#  label="Physics metric Bug Fix Test"):

# Test Dissipationless equations
CodeTools:-Test(expand(Graphene(1)),
[[D[1](n__0)(x,t__0)/(1-u__0(x,t__0)^2)^(1/2)*u__1(x,t__0)+D[1](n__0)(x,t__0)/(1-u__0(x,t__0)^2)^(3/2)*u__0(x,t__0)^2*u__1(x,t__0)+u__0(x,t__0)*D[1]( n__1)(x,t__0)/(1-u__0(x,t__0)^2)^(1/2)+n__0(x,t__0)/(1-u__0(x,t__0)^2)^(3/2)*u__0(x,t__0)^2*D[1](u__1)(x,t__0)+3*D[1](u__0)(x,t__0)*n__0(x,t__0)/(1- u__0(x,t__0)^2)^(3/2)*u__0(x,t__0)*u__1(x,t__0)+3*D[1](u__0)(x,t__0)*u__0(x,t__0)^3*n__0(x,t__0)/(1-u__0(x,t__0)^2)^(5/2)*u__1(x,t__0)+D[1](u__0)(x, t__0)*u__0(x,t__0)^2*n__1(x,t__0)/(1-u__0(x,t__0)^2)^(3/2)+n__0(x,t__0)/(1-u__0(x,t__0)^2)^(1/2)*D[1](u__1)(x,t__0)+D[1](u__0)(x,t__0)*n__1(x,t__0)/( 1-u__0(x,t__0)^2)^(1/2)+D[2](n__0)(x,t__0)/(1-u__0(x,t__0)^2)^(3/2)*u__0(x,t__0)*u__1(x,t__0)+D[2](n__1)(x,t__0)/(1-u__0(x,t__0)^2)^(1/2)+n__0(x,t__0)/(1-u__0(x,t__0)^2)^(3/2)*u__0(x,t__0)*D[2](u__1)(x,t__0)+D[2](u__0)(x,t__0)*n__0(x,t__0)/(1-u__0(x,t__0)^2)^(3/2)*u__1(x,t__0)+3*D[2](u__0)(x,t__0) *n__0(x,t__0)/(1-u__0(x,t__0)^2)^(5/2)*u__0(x,t__0)^2*u__1(x,t__0)+D[2](u__0)(x,t__0)*u__0(x,t__0)*n__1(x,t__0)/(1-u__0(x,t__0)^2)^(3/2) = 0, 2/(-1+ u__0(x,t__0)^2)^2*u__0(x,t__0)^2*D[1](u__1)(x,t__0)*e__0(x,t__0)+2/(-1+u__0(x,t__0)^2)^2*u__0(x,t__0)^2*D[1](u__1)(x,t__0)*P__0(x,t__0)+2*D[1](u__0)( x,t__0)*u__0(x,t__0)^2/(-1+u__0(x,t__0)^2)^2*e__1(x,t__0)+2*D[1](u__0)(x,t__0)*u__0(x,t__0)^2/(-1+u__0(x,t__0)^2)^2*P__1(x,t__0)+2/(-1+u__0(x,t__0)^2)^2*u__0(x,t__0)*D[2](u__1)(x,t__0)*e__0(x,t__0)+2/(-1+u__0(x,t__0)^2)^2*u__0(x,t__0)*D[2](u__1)(x,t__0)*P__0(x,t__0)+2*D[2](u__0)(x,t__0)/(-1+u__0(x ,t__0)^2)^2*u__1(x,t__0)*e__0(x,t__0)+2*D[2](u__0)(x,t__0)/(-1+u__0(x,t__0)^2)^2*u__1(x,t__0)*P__0(x,t__0)+2*D[2](u__0)(x,t__0)*u__0(x,t__0)/(-1+u__0 (x,t__0)^2)^2*e__1(x,t__0)+2*D[2](u__0)(x,t__0)*u__0(x,t__0)/(-1+u__0(x,t__0)^2)^2*P__1(x,t__0)+1/(1-u__0(x,t__0)^2)*u__1(x,t__0)*D[1](e__0)(x,t__0)+ 1/(1-u__0(x,t__0)^2)*u__1(x,t__0)*D[1](P__0)(x,t__0)+1/(1-u__0(x,t__0)^2)*u__0(x,t__0)*D[1](e__1)(x,t__0)+1/(1-u__0(x,t__0)^2)*u__0(x,t__0)*D[1](P__1)(x,t__0)+1/(1-u__0(x,t__0)^2)*D[1](u__1)(x,t__0)*e__0(x,t__0)+1/(1-u__0(x,t__0)^2)*D[1](u__1)(x,t__0)*P__0(x,t__0)+1/(1-u__0(x,t__0)^2)*D[1](u__0)(x ,t__0)*e__1(x,t__0)+1/(1-u__0(x,t__0)^2)*D[1](u__0)(x,t__0)*P__1(x,t__0)+1/(1-u__0(x,t__0)^2)*D[2](e__1)(x,t__0)+1/(1-u__0(x,t__0)^2)*D[2](P__1)(x, t__0)-8*D[2](u__0)(x,t__0)/(-1+u__0(x,t__0)^2)^3*u__0(x,t__0)^2*u__1(x,t__0)*e__0(x,t__0)-8*D[2](u__0)(x,t__0)/(-1+u__0(x,t__0)^2)^3*u__0(x,t__0)^2* u__1(x,t__0)*P__0(x,t__0)-2/(1-u__0(x,t__0)^2)*u__0(x,t__0)^2/(-1+u__0(x,t__0)^2)*u__1(x,t__0)*D[1](e__0)(x,t__0)-2/(1-u__0(x,t__0)^2)*u__0(x,t__0)^2 /(-1+u__0(x,t__0)^2)*u__1(x,t__0)*D[1](P__0)(x,t__0)+4*D[1](u__0)(x,t__0)/(-1+u__0(x,t__0)^2)^2*u__0(x,t__0)*u__1(x,t__0)*e__0(x,t__0)+4*D[1](u__0)(x ,t__0)/(-1+u__0(x,t__0)^2)^2*u__0(x,t__0)*u__1(x,t__0)*P__0(x,t__0)-8*D[1](u__0)(x,t__0)*u__0(x,t__0)^3/(-1+u__0(x,t__0)^2)^3*u__1(x,t__0)*e__0(x, t__0)-8*D[1](u__0)(x,t__0)*u__0(x,t__0)^3/(-1+u__0(x,t__0)^2)^3*u__1(x,t__0)*P__0(x,t__0)-2/(1-u__0(x,t__0)^2)/(-1+u__0(x,t__0)^2)*u__0(x,t__0)*u__1( x,t__0)*D[2](e__0)(x,t__0)-2/(1-u__0(x,t__0)^2)/(-1+u__0(x,t__0)^2)*u__0(x,t__0)*u__1(x,t__0)*D[2](P__0)(x,t__0)-2/(1-u__0(x,t__0)^2)*D[1](u__0)(x, t__0)/(-1+u__0(x,t__0)^2)*u__0(x,t__0)*u__1(x,t__0)*e__0(x,t__0)-2/(1-u__0(x,t__0)^2)*D[1](u__0)(x,t__0)/(-1+u__0(x,t__0)^2)*u__0(x,t__0)*u__1(x,t__0)*P__0(x,t__0)-D[2](P__1)(x,t__0) = AA*n__0(x,t__0)/(1-u__0(x,t__0)^2)^(1/2)*u__0(x,t__0)*d1*d2*D[1,1,1](n__0)(x,t__0)+AA*n__0(x,t__0)/(1-u__0(x,t__0)^2)^(1/2)*u__0(x,t__0)*D[1](n__1)(x,t__0)+D[1](n__0)(x,t__0)*AA*n__0(x,t__0)/(1-u__0(x,t__0)^2)^(1/2)*u__1(x,t__0)+D[1](n__0)(x,t__0)*AA*n__0(x,t__0)/(1-u__0(x,t__0)^2)^(3/2)*u__0(x,t__0)^2*u__1(x,t__0)+D[1](n__0)(x,t__0)*u__0(x,t__0)*AA*n__1(x,t__0)/(1-u__0(x,t__0)^2)^(1/2), 1/(1-u__0(x,t__0)^2) *u__0(x,t__0)*D[1](u__0)(x,t__0)*e__1(x,t__0)+e__0(x,t__0)/(1-u__0(x,t__0)^2)*u__0(x,t__0)*D[1](u__1)(x,t__0)+e__0(x,t__0)*D[1](u__0)(x,t__0)/(1-u__0 (x,t__0)^2)*u__1(x,t__0)-2*e__0(x,t__0)*D[1](u__0)(x,t__0)/(-1+u__0(x,t__0)^2)*u__0(x,t__0)^2*u__1(x,t__0)/(1-u__0(x,t__0)^2)+1/(1-u__0(x,t__0)^2)* u__0(x,t__0)*D[1](u__0)(x,t__0)*P__1(x,t__0)+P__0(x,t__0)/(1-u__0(x,t__0)^2)*u__0(x,t__0)*D[1](u__1)(x,t__0)+P__0(x,t__0)*D[1](u__0)(x,t__0)/(1-u__0( x,t__0)^2)*u__1(x,t__0)-2*P__0(x,t__0)*D[1](u__0)(x,t__0)/(-1+u__0(x,t__0)^2)*u__0(x,t__0)^2*u__1(x,t__0)/(1-u__0(x,t__0)^2)+1/(1-u__0(x,t__0)^2)*D[2 ](u__0)(x,t__0)*e__1(x,t__0)+e__0(x,t__0)/(1-u__0(x,t__0)^2)*D[2](u__1)(x,t__0)-2*e__0(x,t__0)/(-1+u__0(x,t__0)^2)*u__0(x,t__0)*u__1(x,t__0)/(1-u__0( x,t__0)^2)*D[2](u__0)(x,t__0)+1/(1-u__0(x,t__0)^2)*D[2](u__0)(x,t__0)*P__1(x,t__0)+P__0(x,t__0)/(1-u__0(x,t__0)^2)*D[2](u__1)(x,t__0)-2*P__0(x,t__0)/ (-1+u__0(x,t__0)^2)*u__0(x,t__0)*u__1(x,t__0)/(1-u__0(x,t__0)^2)*D[2](u__0)(x,t__0)+D[2](P__0)(x,t__0)*u__1(x,t__0)+D[2](P__1)(x,t__0)*u__0(x,t__0)+D [1](P__1)(x,t__0) = -AA*n__0(x,t__0)/(1-u__0(x,t__0)^2)^(1/2)*D[1,1,1](n__0)(x,t__0)*u__0(x,t__0)^2*d1*d2+AA*n__0(x,t__0)/(1-u__0(x,t__0)^2)^(1/2)*d1 *d2*D[1,1,1](n__0)(x,t__0)-2*AA*n__0(x,t__0)/(1-u__0(x,t__0)^2)^(1/2)*D[1](n__0)(x,t__0)*u__0(x,t__0)*u__1(x,t__0)-AA*n__0(x,t__0)/(1-u__0(x,t__0)^2) ^(1/2)*D[1](n__1)(x,t__0)*u__0(x,t__0)^2+AA*n__0(x,t__0)/(1-u__0(x,t__0)^2)^(1/2)*D[1](n__1)(x,t__0)-AA*n__0(x,t__0)/(1-u__0(x,t__0)^2)^(3/2)*u__0(x, t__0)^3*u__1(x,t__0)*D[1](n__0)(x,t__0)+AA*n__0(x,t__0)/(1-u__0(x,t__0)^2)^(3/2)*u__0(x,t__0)*u__1(x,t__0)*D[1](n__0)(x,t__0)-AA*n__1(x,t__0)/(1-u__0 (x,t__0)^2)^(1/2)*D[1](n__0)(x,t__0)*u__0(x,t__0)^2+AA*n__1(x,t__0)/(1-u__0(x,t__0)^2)^(1/2)*D[1](n__0)(x,t__0)]],
label="1st-Order Dissipationless Code Generation"):

end proc:

Graphene := proc(
  e_order::integer:=1, # highest order in epsilon to keep (leading order is e_order 1)
  {leading_order_eqs::integer:=1, # Leading order of perturbation expansion for dependent variable
   t_num::integer:=e_order-leading_order_eqs+1, # number of time scales to implement
   MMS::truefalse:=false}, # if true (default: false), use the method of
                           # multiple scales instead of the Poincare-Lindstedt method
  $)
local
  PDEs,
  cleaner_PDES,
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
  ind_vars,
  assumptions,
  constantsToReplace,
  unit,
  pdes,
  IndDefs,
  DepDefs,
  new_ind_vars:

# Load packages
read("MultipleScales.mpl"):

interface(ansi=true, errorbreak=2):

# Define our system of equations
PDEs :=
[diff(n(x,t),x)*Gamma(x,t)*u(x,t)+n(x,t)*diff(Gamma(x,t),x)*u(x,t)+n(x,t)*Gamma(x,t)*diff(u(x,t),x)+n(x,t)*diff(Gamma(x,t),t)+diff(n(x,t),t)*
Gamma(x,t) = 0, (diff(e(x,t),x)+diff(P(x,t),x))*Gamma(x,t)^2*u(x,t)+2*(e(x,t)+P(x,t))*Gamma(x,t)*u(x,t)*diff(Gamma(x,t),x)+(e(x,t)+P(x,t))*Gamma(x,t
)^2*diff(u(x,t),x)+(diff(e(x,t),t)+diff(P(x,t),t))*Gamma(x,t)^2+2*(e(x,t)+P(x,t))*Gamma(x,t)*diff(Gamma(x,t),t)-diff(P(x,t),t) = AA*(diff(n(x,t),x)+
epsilon*d1*d2*diff(diff(diff(n(x,t),x),x),x))*n(x,t)*Gamma(x,t)*u(x,t), Gamma(x,t)^2*u(x,t)*diff(u(x,t),x)*e(x,t)+Gamma(x,t)^2*u(x,t)*diff(u(x,t),x)*
P(x,t)+Gamma(x,t)^2*diff(u(x,t),t)*e(x,t)+Gamma(x,t)^2*diff(u(x,t),t)*P(x,t)+diff(P(x,t),t)*u(x,t)+diff(P(x,t),x) = -Gamma(x,t)*n(x,t)*AA*(diff(n(x,t
),x)+epsilon*d1*d2*diff(diff(diff(n(x,t),x),x),x))*(u(x,t)^2-1)]:

# Dissipation
PDEs :=
[-1/ee/temp(x,t)^3*(-2*temp(x,t)*chempot(x,t)*diff(temp(x,t),x)*Gamma(x,t)*u(x,t)^2*diff(Gamma(x,t),x)*ee*epsilon*sigma_Q-2*temp(x,t)*chempot(x,t)*
diff(temp(x,t),t)*Gamma(x,t)*u(x,t)*diff(Gamma(x,t),x)*ee*epsilon*sigma_Q+AA*temp(x,t)^3*diff(diff(diff(diff(n(x,t),t),x),x),x)*Gamma(x,t)*u(x,t)*d1*
d2*epsilon^2*sigma_Q+AA*temp(x,t)^3*diff(diff(diff(n(x,t),x),x),x)*Gamma(x,t)*diff(u(x,t),t)*d1*d2*epsilon^2*sigma_Q+AA*temp(x,t)^3*diff(diff(diff(n(
x,t),x),x),x)*u(x,t)*diff(Gamma(x,t),t)*d1*d2*epsilon^2*sigma_Q-2*temp(x,t)*chempot(x,t)*diff(temp(x,t),x)*Gamma(x,t)*u(x,t)*diff(Gamma(x,t),t)*ee*
epsilon*sigma_Q-2*temp(x,t)*chempot(x,t)*diff(temp(x,t),x)*Gamma(x,t)^2*u(x,t)*diff(u(x,t),x)*ee*epsilon*sigma_Q+AA*temp(x,t)^3*diff(diff(n(x,t),t),x
)*Gamma(x,t)*u(x,t)*epsilon*sigma_Q+AA*temp(x,t)^3*diff(n(x,t),x)*Gamma(x,t)*diff(u(x,t),t)*epsilon*sigma_Q+AA*temp(x,t)^3*diff(n(x,t),x)*u(x,t)*diff
(Gamma(x,t),t)*epsilon*sigma_Q+temp(x,t)^2*diff(chempot(x,t),x)*Gamma(x,t)^2*diff(u(x,t),t)*ee*epsilon*sigma_Q+2*temp(x,t)^2*diff(chempot(x,t),t)*
Gamma(x,t)*diff(Gamma(x,t),t)*ee*epsilon*sigma_Q-temp(x,t)*chempot(x,t)*diff(diff(temp(x,t),t),t)*Gamma(x,t)^2*ee*epsilon*sigma_Q+2*chempot(x,t)*diff
(temp(x,t),x)^2*Gamma(x,t)^2*u(x,t)^2*ee*epsilon*sigma_Q+temp(x,t)^2*diff(diff(chempot(x,t),x),x)*Gamma(x,t)^2*u(x,t)^2*ee*epsilon*sigma_Q+2*temp(x,t
)^2*diff(diff(chempot(x,t),t),x)*Gamma(x,t)^2*u(x,t)*ee*epsilon*sigma_Q+temp(x,t)^2*diff(chempot(x,t),t)*Gamma(x,t)^2*diff(u(x,t),x)*ee*epsilon*
sigma_Q-2*temp(x,t)*diff(chempot(x,t),t)*diff(temp(x,t),t)*Gamma(x,t)^2*ee*epsilon*sigma_Q+AA*temp(x,t)^3*diff(n(x,t),x)*diff(Gamma(x,t),x)*epsilon*
sigma_Q-temp(x,t)*chempot(x,t)*diff(diff(temp(x,t),x),x)*ee*epsilon*sigma_Q+2*chempot(x,t)*diff(temp(x,t),t)^2*Gamma(x,t)^2*ee*epsilon*sigma_Q+2*temp
(x,t)*diff(chempot(x,t),t)*diff(temp(x,t),t)*ee*epsilon*sigma_Q+temp(x,t)^2*diff(diff(chempot(x,t),t),t)*Gamma(x,t)^2*ee*epsilon*sigma_Q+temp(x,t)*
chempot(x,t)*diff(diff(temp(x,t),t),t)*ee*epsilon*sigma_Q-2*temp(x,t)*diff(chempot(x,t),x)*diff(temp(x,t),x)*ee*epsilon*sigma_Q+AA*temp(x,t)^3*diff(
diff(n(x,t),x),x)*Gamma(x,t)*epsilon*sigma_Q+temp(x,t)^3*diff(n(x,t),t)*Gamma(x,t)*ee^2+temp(x,t)^3*n(x,t)*diff(Gamma(x,t),t)*ee^2-2*chempot(x,t)*
diff(temp(x,t),t)^2*ee*epsilon*sigma_Q-temp(x,t)^2*diff(diff(chempot(x,t),t),t)*ee*epsilon*sigma_Q+2*chempot(x,t)*diff(temp(x,t),x)^2*ee*epsilon*
sigma_Q+temp(x,t)^3*n(x,t)*Gamma(x,t)*diff(u(x,t),x)*ee^2+temp(x,t)^3*n(x,t)*u(x,t)*diff(Gamma(x,t),x)*ee^2+temp(x,t)^3*diff(n(x,t),x)*Gamma(x,t)*u(x
,t)*ee^2+temp(x,t)^2*diff(diff(chempot(x,t),x),x)*ee*epsilon*sigma_Q-2*temp(x,t)*diff(chempot(x,t),x)*diff(temp(x,t),x)*Gamma(x,t)^2*u(x,t)^2*ee*
epsilon*sigma_Q-2*temp(x,t)*chempot(x,t)*diff(temp(x,t),t)*Gamma(x,t)*diff(Gamma(x,t),t)*ee*epsilon*sigma_Q-temp(x,t)*chempot(x,t)*diff(temp(x,t),x)*
Gamma(x,t)^2*diff(u(x,t),t)*ee*epsilon*sigma_Q+2*temp(x,t)^2*diff(chempot(x,t),t)*Gamma(x,t)*u(x,t)*diff(Gamma(x,t),x)*ee*epsilon*sigma_Q-2*temp(x,t)
*diff(chempot(x,t),t)*diff(temp(x,t),x)*Gamma(x,t)^2*u(x,t)*ee*epsilon*sigma_Q+AA*temp(x,t)^3*diff(diff(diff(n(x,t),x),x),x)*diff(Gamma(x,t),x)*d1*d2
*epsilon^2*sigma_Q-2*temp(x,t)*chempot(x,t)*diff(diff(temp(x,t),t),x)*Gamma(x,t)^2*u(x,t)*ee*epsilon*sigma_Q-temp(x,t)*chempot(x,t)*diff(diff(temp(x,
t),x),x)*Gamma(x,t)^2*u(x,t)^2*ee*epsilon*sigma_Q+2*temp(x,t)^2*diff(chempot(x,t),x)*Gamma(x,t)^2*u(x,t)*diff(u(x,t),x)*ee*epsilon*sigma_Q+AA*temp(x,
t)^3*diff(diff(diff(diff(n(x,t),x),x),x),x)*Gamma(x,t)*d1*d2*epsilon^2*sigma_Q+2*temp(x,t)^2*diff(chempot(x,t),x)*Gamma(x,t)*u(x,t)*diff(Gamma(x,t),t
)*ee*epsilon*sigma_Q-temp(x,t)*chempot(x,t)*diff(temp(x,t),t)*Gamma(x,t)^2*diff(u(x,t),x)*ee*epsilon*sigma_Q-2*temp(x,t)*diff(chempot(x,t),x)*diff(
temp(x,t),t)*Gamma(x,t)^2*u(x,t)*ee*epsilon*sigma_Q+4*chempot(x,t)*diff(temp(x,t),x)*diff(temp(x,t),t)*Gamma(x,t)^2*u(x,t)*ee*epsilon*sigma_Q+2*temp(
x,t)^2*diff(chempot(x,t),x)*Gamma(x,t)*u(x,t)^2*diff(Gamma(x,t),x)*ee*epsilon*sigma_Q) = 0, 1/d*(d*((diff(e(x,t),x)+diff(P(x,t),x))*Gamma(x,t)^2*u(x,
t)+2*(e(x,t)+P(x,t))*Gamma(x,t)*u(x,t)*diff(Gamma(x,t),x)+(e(x,t)+P(x,t))*Gamma(x,t)^2*diff(u(x,t),x))-epsilon*eta*(2*d*((2*Gamma(x,t)*u(x,t)^2*diff(
Gamma(x,t),x)+2*Gamma(x,t)^2*u(x,t)*diff(u(x,t),x))*Gamma(x,t)^2*u(x,t)*(diff(Gamma(x,t),x)*u(x,t)+Gamma(x,t)*diff(u(x,t),x))+2*(Gamma(x,t)^2*u(x,t)^
2+1)*Gamma(x,t)*u(x,t)*(diff(Gamma(x,t),x)*u(x,t)+Gamma(x,t)*diff(u(x,t),x))*diff(Gamma(x,t),x)+(Gamma(x,t)^2*u(x,t)^2+1)*Gamma(x,t)^2*diff(u(x,t),x)
*(diff(Gamma(x,t),x)*u(x,t)+Gamma(x,t)*diff(u(x,t),x))+(Gamma(x,t)^2*u(x,t)^2+1)*Gamma(x,t)^2*u(x,t)*(diff(diff(Gamma(x,t),x),x)*u(x,t)+2*diff(Gamma(
x,t),x)*diff(u(x,t),x)+Gamma(x,t)*diff(diff(u(x,t),x),x)))+d*((2*Gamma(x,t)*u(x,t)^2*diff(Gamma(x,t),x)+2*Gamma(x,t)^2*u(x,t)*diff(u(x,t),x))*(Gamma(
x,t)^2-1)*(diff(Gamma(x,t),t)*u(x,t)+Gamma(x,t)*diff(u(x,t),t))+2*(Gamma(x,t)^2*u(x,t)^2+1)*Gamma(x,t)*diff(Gamma(x,t),x)*(diff(Gamma(x,t),t)*u(x,t)+
Gamma(x,t)*diff(u(x,t),t))+(Gamma(x,t)^2*u(x,t)^2+1)*(Gamma(x,t)^2-1)*(diff(diff(Gamma(x,t),t),x)*u(x,t)+diff(Gamma(x,t),t)*diff(u(x,t),x)+diff(Gamma
(x,t),x)*diff(u(x,t),t)+Gamma(x,t)*diff(diff(u(x,t),t),x)))-d*(4*Gamma(x,t)^3*u(x,t)^2*diff(Gamma(x,t),x)^2+2*Gamma(x,t)^4*u(x,t)*diff(Gamma(x,t),x)*
diff(u(x,t),x)+Gamma(x,t)^4*u(x,t)^2*diff(diff(Gamma(x,t),x),x))-2*d*(2*Gamma(x,t)*u(x,t)*(Gamma(x,t)^2-1)*diff(Gamma(x,t),t)*diff(Gamma(x,t),x)+
Gamma(x,t)^2*diff(u(x,t),x)*(Gamma(x,t)^2-1)*diff(Gamma(x,t),t)+2*Gamma(x,t)^3*u(x,t)*diff(Gamma(x,t),x)*diff(Gamma(x,t),t)+Gamma(x,t)^2*u(x,t)*(
Gamma(x,t)^2-1)*diff(diff(Gamma(x,t),t),x))+d*(4*Gamma(x,t)^3*u(x,t)^2*(diff(Gamma(x,t),t)*u(x,t)+Gamma(x,t)*diff(u(x,t),t))*diff(Gamma(x,t),x)+2*
Gamma(x,t)^4*u(x,t)*(diff(Gamma(x,t),t)*u(x,t)+Gamma(x,t)*diff(u(x,t),t))*diff(u(x,t),x)+Gamma(x,t)^4*u(x,t)^2*(diff(diff(Gamma(x,t),t),x)*u(x,t)+
diff(Gamma(x,t),t)*diff(u(x,t),x)+diff(Gamma(x,t),x)*diff(u(x,t),t)+Gamma(x,t)*diff(diff(u(x,t),t),x)))-d*((2*Gamma(x,t)*u(x,t)^2*diff(Gamma(x,t),x)+
2*Gamma(x,t)^2*u(x,t)*diff(u(x,t),x))*(Gamma(x,t)^2-1)*diff(Gamma(x,t),x)+2*(Gamma(x,t)^2*u(x,t)^2+1)*Gamma(x,t)*diff(Gamma(x,t),x)^2+(Gamma(x,t)^2*u
(x,t)^2+1)*(Gamma(x,t)^2-1)*diff(diff(Gamma(x,t),x),x))-2*(diff(diff(Gamma(x,t),x),x)*u(x,t)+2*diff(Gamma(x,t),x)*diff(u(x,t),x)+Gamma(x,t)*diff(diff
(u(x,t),x),x)+diff(diff(Gamma(x,t),t),x))*(Gamma(x,t)^2*u(x,t)^2+1)*Gamma(x,t)^2*u(x,t)-2*(diff(Gamma(x,t),x)*u(x,t)+Gamma(x,t)*diff(u(x,t),x)+diff(
Gamma(x,t),t))*(2*Gamma(x,t)*u(x,t)^2*diff(Gamma(x,t),x)+2*Gamma(x,t)^2*u(x,t)*diff(u(x,t),x))*Gamma(x,t)^2*u(x,t)-4*(diff(Gamma(x,t),x)*u(x,t)+Gamma
(x,t)*diff(u(x,t),x)+diff(Gamma(x,t),t))*(Gamma(x,t)^2*u(x,t)^2+1)*Gamma(x,t)*u(x,t)*diff(Gamma(x,t),x)-2*(diff(Gamma(x,t),x)*u(x,t)+Gamma(x,t)*diff(
u(x,t),x)+diff(Gamma(x,t),t))*(Gamma(x,t)^2*u(x,t)^2+1)*Gamma(x,t)^2*diff(u(x,t),x)-2*(diff(diff(Gamma(x,t),x),x)*u(x,t)+2*diff(Gamma(x,t),x)*diff(u(
x,t),x)+Gamma(x,t)*diff(diff(u(x,t),x),x)+diff(diff(Gamma(x,t),t),x))*Gamma(x,t)^2*u(x,t)*(-Gamma(x,t)^2+1)-4*(diff(Gamma(x,t),x)*u(x,t)+Gamma(x,t)*
diff(u(x,t),x)+diff(Gamma(x,t),t))*Gamma(x,t)*u(x,t)*(-Gamma(x,t)^2+1)*diff(Gamma(x,t),x)-2*(diff(Gamma(x,t),x)*u(x,t)+Gamma(x,t)*diff(u(x,t),x)+diff
(Gamma(x,t),t))*Gamma(x,t)^2*diff(u(x,t),x)*(-Gamma(x,t)^2+1)+4*(diff(Gamma(x,t),x)*u(x,t)+Gamma(x,t)*diff(u(x,t),x)+diff(Gamma(x,t),t))*Gamma(x,t)^3
*u(x,t)*diff(Gamma(x,t),x))-epsilon*zeta*d*(2*Gamma(x,t)*u(x,t)*(diff(Gamma(x,t),x)*u(x,t)+Gamma(x,t)*diff(u(x,t),x)+diff(Gamma(x,t),t))*diff(Gamma(x
,t),x)+Gamma(x,t)^2*diff(u(x,t),x)*(diff(Gamma(x,t),x)*u(x,t)+Gamma(x,t)*diff(u(x,t),x)+diff(Gamma(x,t),t))+Gamma(x,t)^2*u(x,t)*(diff(diff(Gamma(x,t)
,x),x)*u(x,t)+2*diff(Gamma(x,t),x)*diff(u(x,t),x)+Gamma(x,t)*diff(diff(u(x,t),x),x)+diff(diff(Gamma(x,t),t),x)))+d*((diff(e(x,t),t)+diff(P(x,t),t))*
Gamma(x,t)^2+2*(e(x,t)+P(x,t))*Gamma(x,t)*diff(Gamma(x,t),t))-d*diff(P(x,t),t)-epsilon*eta*(2*d*(4*Gamma(x,t)^3*u(x,t)^2*(diff(Gamma(x,t),x)*u(x,t)+
Gamma(x,t)*diff(u(x,t),x))*diff(Gamma(x,t),t)+2*Gamma(x,t)^4*u(x,t)*(diff(Gamma(x,t),x)*u(x,t)+Gamma(x,t)*diff(u(x,t),x))*diff(u(x,t),t)+Gamma(x,t)^4
*u(x,t)^2*(diff(diff(Gamma(x,t),t),x)*u(x,t)+diff(Gamma(x,t),t)*diff(u(x,t),x)+diff(Gamma(x,t),x)*diff(u(x,t),t)+Gamma(x,t)*diff(diff(u(x,t),t),x)))+
2*d*(2*Gamma(x,t)^3*diff(Gamma(x,t),t)*u(x,t)*(diff(Gamma(x,t),t)*u(x,t)+Gamma(x,t)*diff(u(x,t),t))+2*(Gamma(x,t)^2-1)*Gamma(x,t)*u(x,t)*(diff(Gamma(
x,t),t)*u(x,t)+Gamma(x,t)*diff(u(x,t),t))*diff(Gamma(x,t),t)+(Gamma(x,t)^2-1)*Gamma(x,t)^2*diff(u(x,t),t)*(diff(Gamma(x,t),t)*u(x,t)+Gamma(x,t)*diff(
u(x,t),t))+(Gamma(x,t)^2-1)*Gamma(x,t)^2*u(x,t)*(diff(diff(Gamma(x,t),t),t)*u(x,t)+2*diff(Gamma(x,t),t)*diff(u(x,t),t)+Gamma(x,t)*diff(diff(u(x,t),t)
,t)))-2*d*(2*Gamma(x,t)*u(x,t)*(Gamma(x,t)^2-1)*diff(Gamma(x,t),t)*diff(Gamma(x,t),x)+Gamma(x,t)^2*diff(u(x,t),t)*(Gamma(x,t)^2-1)*diff(Gamma(x,t),x)
+2*Gamma(x,t)^3*u(x,t)*diff(Gamma(x,t),x)*diff(Gamma(x,t),t)+Gamma(x,t)^2*u(x,t)*(Gamma(x,t)^2-1)*diff(diff(Gamma(x,t),t),x))-2*d*(4*(Gamma(x,t)^2-1)
*diff(Gamma(x,t),t)^2*Gamma(x,t)+(Gamma(x,t)^2-1)^2*diff(diff(Gamma(x,t),t),t))-2*(diff(diff(Gamma(x,t),t),x)*u(x,t)+diff(Gamma(x,t),x)*diff(u(x,t),t
)+diff(Gamma(x,t),t)*diff(u(x,t),x)+Gamma(x,t)*diff(diff(u(x,t),t),x)+diff(diff(Gamma(x,t),t),t))*Gamma(x,t)^4*u(x,t)^2-8*(diff(Gamma(x,t),x)*u(x,t)+
Gamma(x,t)*diff(u(x,t),x)+diff(Gamma(x,t),t))*Gamma(x,t)^3*u(x,t)^2*diff(Gamma(x,t),t)-4*(diff(Gamma(x,t),x)*u(x,t)+Gamma(x,t)*diff(u(x,t),x)+diff(
Gamma(x,t),t))*Gamma(x,t)^4*u(x,t)*diff(u(x,t),t)-2*(diff(diff(Gamma(x,t),t),x)*u(x,t)+diff(Gamma(x,t),x)*diff(u(x,t),t)+diff(Gamma(x,t),t)*diff(u(x,
t),x)+Gamma(x,t)*diff(diff(u(x,t),t),x)+diff(diff(Gamma(x,t),t),t))*(Gamma(x,t)^2-1)*(-Gamma(x,t)^2+1)-4*(diff(Gamma(x,t),x)*u(x,t)+Gamma(x,t)*diff(u
(x,t),x)+diff(Gamma(x,t),t))*Gamma(x,t)*diff(Gamma(x,t),t)*(-Gamma(x,t)^2+1)+4*(diff(Gamma(x,t),x)*u(x,t)+Gamma(x,t)*diff(u(x,t),x)+diff(Gamma(x,t),t
))*(Gamma(x,t)^2-1)*Gamma(x,t)*diff(Gamma(x,t),t))-epsilon*zeta*d*(2*Gamma(x,t)*diff(Gamma(x,t),t)*(diff(Gamma(x,t),x)*u(x,t)+Gamma(x,t)*diff(u(x,t),
x)+diff(Gamma(x,t),t))+(Gamma(x,t)^2-1)*(diff(diff(Gamma(x,t),t),x)*u(x,t)+diff(Gamma(x,t),x)*diff(u(x,t),t)+diff(Gamma(x,t),t)*diff(u(x,t),x)+Gamma(
x,t)*diff(diff(u(x,t),t),x)+diff(diff(Gamma(x,t),t),t)))) = 1/ee^2/temp(x,t)^2*AA*(diff(n(x,t),x)+epsilon*d1*d2*diff(diff(diff(n(x,t),x),x),x))*(AA*
Gamma(x,t)*temp(x,t)^2*diff(diff(diff(n(x,t),x),x),x)*d1*d2*epsilon^2*sigma_Q+Gamma(x,t)^2*u(x,t)^2*temp(x,t)*diff(chempot(x,t),x)*ee*epsilon*sigma_Q
-Gamma(x,t)^2*u(x,t)^2*chempot(x,t)*diff(temp(x,t),x)*ee*epsilon*sigma_Q+epsilon*sigma_Q*Gamma(x,t)^2*u(x,t)*diff(chempot(x,t),t)*temp(x,t)*ee-
epsilon*sigma_Q*Gamma(x,t)^2*u(x,t)*chempot(x,t)*diff(temp(x,t),t)*ee+AA*Gamma(x,t)*temp(x,t)^2*diff(n(x,t),x)*epsilon*sigma_Q+ee^2*n(x,t)*Gamma(x,t)
*u(x,t)*temp(x,t)^2+epsilon*sigma_Q*diff(chempot(x,t),x)*temp(x,t)*ee-epsilon*sigma_Q*chempot(x,t)*diff(temp(x,t),x)*ee), 1/d*(-2*Gamma(x,t)^4*u(x,t)
^3*diff(u(x,t),x)*diff(Gamma(x,t),t)*d*epsilon*eta+2*Gamma(x,t)^4*u(x,t)^2*diff(Gamma(x,t),x)*diff(u(x,t),x)*d*epsilon*eta-2*Gamma(x,t)^3*u(x,t)^2*
diff(u(x,t),x)*diff(u(x,t),t)*d*epsilon*eta-3*Gamma(x,t)^2*u(x,t)^3*diff(Gamma(x,t),x)*diff(u(x,t),t)*d*epsilon*eta-3*Gamma(x,t)^2*u(x,t)^3*diff(u(x,
t),x)*diff(Gamma(x,t),t)*d*epsilon*eta-2*Gamma(x,t)*u(x,t)^4*diff(Gamma(x,t),x)*diff(Gamma(x,t),t)*d*epsilon*eta-2*u(x,t)*Gamma(x,t)^4*diff(Gamma(x,t
),x)*diff(u(x,t),t)*epsilon*eta+4*u(x,t)*Gamma(x,t)^2*diff(Gamma(x,t),x)*diff(u(x,t),t)*epsilon*eta+u(x,t)*Gamma(x,t)^2*diff(diff(Gamma(x,t),t),t)*d*
epsilon*eta+2*u(x,t)*Gamma(x,t)*diff(Gamma(x,t),t)^2*d*epsilon*eta-u(x,t)*Gamma(x,t)*diff(diff(u(x,t),t),x)*d*epsilon*zeta-u(x,t)*diff(Gamma(x,t),x)*
diff(u(x,t),t)*d*epsilon*zeta-u(x,t)*diff(u(x,t),x)*diff(Gamma(x,t),t)*d*epsilon*zeta-2*u(x,t)*Gamma(x,t)^4*diff(u(x,t),x)*diff(Gamma(x,t),t)*epsilon
*eta-6*u(x,t)*Gamma(x,t)^3*diff(u(x,t),x)^2*d*epsilon*eta-3*u(x,t)*Gamma(x,t)^3*diff(diff(u(x,t),t),x)*d*epsilon*eta+4*u(x,t)*Gamma(x,t)^2*diff(u(x,t
),x)*diff(Gamma(x,t),t)*epsilon*eta+u(x,t)*Gamma(x,t)^2*diff(diff(Gamma(x,t),x),x)*d*epsilon*eta+2*u(x,t)*Gamma(x,t)*diff(Gamma(x,t),x)^2*d*epsilon*
eta-u(x,t)*Gamma(x,t)*diff(diff(u(x,t),t),x)*d*epsilon*eta-u(x,t)*diff(Gamma(x,t),x)*diff(u(x,t),t)*d*epsilon*eta-u(x,t)*diff(u(x,t),x)*diff(Gamma(x,
t),t)*d*epsilon*eta-2*Gamma(x,t)^5*u(x,t)^3*diff(u(x,t),x)^2*d*epsilon*eta-4*Gamma(x,t)^3*diff(u(x,t),x)*diff(u(x,t),t)*d*epsilon*eta+2*Gamma(x,t)^2*
diff(Gamma(x,t),x)*diff(u(x,t),x)*d*epsilon*eta+2*Gamma(x,t)^4*diff(Gamma(x,t),t)*diff(u(x,t),t)*d*epsilon*eta-6*Gamma(x,t)^2*diff(Gamma(x,t),t)*diff
(u(x,t),t)*d*epsilon*eta+2*Gamma(x,t)*diff(Gamma(x,t),x)*diff(Gamma(x,t),t)*d*epsilon*eta-Gamma(x,t)^3*diff(u(x,t),x)*diff(u(x,t),t)*d*epsilon*zeta-
Gamma(x,t)^2*diff(Gamma(x,t),t)*diff(u(x,t),t)*d*epsilon*zeta-u(x,t)*Gamma(x,t)^3*diff(u(x,t),x)^2*d*epsilon*zeta+2*Gamma(x,t)^5*u(x,t)^2*diff(u(x,t)
,x)*diff(u(x,t),t)*epsilon*eta+2*Gamma(x,t)^4*u(x,t)^3*diff(Gamma(x,t),x)*diff(u(x,t),t)*epsilon*eta+2*Gamma(x,t)^4*u(x,t)^2*diff(Gamma(x,t),t)*diff(
u(x,t),t)*epsilon*eta-Gamma(x,t)^3*u(x,t)^2*diff(diff(u(x,t),t),t)*d*epsilon*eta-Gamma(x,t)^2*u(x,t)^3*diff(diff(Gamma(x,t),t),t)*d*epsilon*eta-2*
Gamma(x,t)*u(x,t)^3*diff(Gamma(x,t),t)^2*d*epsilon*eta+2*Gamma(x,t)^4*u(x,t)^4*diff(Gamma(x,t),x)*diff(u(x,t),x)*epsilon*eta+2*Gamma(x,t)^4*u(x,t)^3*
diff(u(x,t),x)*diff(Gamma(x,t),t)*epsilon*eta-2*Gamma(x,t)^4*u(x,t)^2*diff(Gamma(x,t),x)*diff(u(x,t),x)*epsilon*eta-Gamma(x,t)^3*u(x,t)^3*diff(diff(u
(x,t),t),x)*d*epsilon*eta-Gamma(x,t)^2*u(x,t)^4*diff(diff(Gamma(x,t),t),x)*d*epsilon*eta-2*Gamma(x,t)^3*u(x,t)^2*diff(diff(u(x,t),x),x)*d*epsilon*eta
-Gamma(x,t)^2*u(x,t)^3*diff(diff(Gamma(x,t),x),x)*d*epsilon*eta-2*Gamma(x,t)*u(x,t)^3*diff(Gamma(x,t),x)^2*d*epsilon*eta+4*Gamma(x,t)^2*u(x,t)^2*diff
(Gamma(x,t),x)*diff(u(x,t),x)*epsilon*eta-2*u(x,t)*Gamma(x,t)^5*diff(u(x,t),t)^2*d*epsilon*eta-diff(diff(Gamma(x,t),t),x)*d*epsilon*zeta-diff(diff(
Gamma(x,t),t),x)*d*epsilon*eta+Gamma(x,t)^2*diff(u(x,t),t)*d*e(x,t)+Gamma(x,t)^2*diff(u(x,t),t)*d*P(x,t)+2*u(x,t)*diff(diff(Gamma(x,t),t),t)*epsilon*
eta+2*u(x,t)^2*diff(diff(Gamma(x,t),t),x)*epsilon*eta+2*Gamma(x,t)*diff(diff(u(x,t),x),x)*epsilon*eta+2*u(x,t)*diff(diff(Gamma(x,t),x),x)*epsilon*eta
+4*diff(Gamma(x,t),x)*diff(u(x,t),x)*epsilon*eta-u(x,t)*diff(diff(Gamma(x,t),x),x)*d*epsilon*eta+2*u(x,t)*Gamma(x,t)*diff(diff(u(x,t),t),x)*epsilon*
eta+2*u(x,t)*diff(Gamma(x,t),x)*diff(u(x,t),t)*epsilon*eta+2*u(x,t)*diff(u(x,t),x)*diff(Gamma(x,t),t)*epsilon*eta-u(x,t)*diff(diff(Gamma(x,t),t),t)*d
*epsilon*eta-u(x,t)*diff(diff(Gamma(x,t),t),t)*d*epsilon*zeta+Gamma(x,t)^2*u(x,t)*d*diff(u(x,t),x)*e(x,t)+Gamma(x,t)^2*u(x,t)*d*diff(u(x,t),x)*P(x,t)
-2*Gamma(x,t)^5*diff(u(x,t),x)*diff(u(x,t),t)*epsilon*eta-2*Gamma(x,t)^4*diff(Gamma(x,t),t)*diff(u(x,t),t)*epsilon*eta+4*Gamma(x,t)^3*diff(u(x,t),x)*
diff(u(x,t),t)*epsilon*eta-Gamma(x,t)^3*diff(diff(u(x,t),t),t)*d*epsilon*eta+4*Gamma(x,t)^2*diff(Gamma(x,t),t)*diff(u(x,t),t)*epsilon*eta+Gamma(x,t)^
2*diff(diff(Gamma(x,t),t),x)*d*epsilon*eta+Gamma(x,t)*diff(diff(u(x,t),t),t)*d*epsilon*eta+2*diff(Gamma(x,t),t)*diff(u(x,t),t)*d*epsilon*eta-2*u(x,t)
*Gamma(x,t)^5*diff(u(x,t),x)^2*epsilon*eta-u(x,t)^2*diff(diff(Gamma(x,t),t),x)*d*epsilon*zeta+2*Gamma(x,t)^5*u(x,t)^3*diff(u(x,t),x)^2*epsilon*eta-u(
x,t)^2*diff(diff(Gamma(x,t),t),x)*d*epsilon*eta-2*Gamma(x,t)*diff(diff(u(x,t),x),x)*d*epsilon*eta-4*diff(Gamma(x,t),x)*diff(u(x,t),x)*d*epsilon*eta-
Gamma(x,t)*diff(diff(u(x,t),x),x)*d*epsilon*zeta-u(x,t)*diff(diff(Gamma(x,t),x),x)*d*epsilon*zeta-2*diff(Gamma(x,t),x)*diff(u(x,t),x)*d*epsilon*zeta+
4*u(x,t)*Gamma(x,t)^3*diff(u(x,t),x)^2*epsilon*eta+u(x,t)*d*diff(P(x,t),t)+2*diff(diff(Gamma(x,t),t),x)*epsilon*eta-12*Gamma(x,t)^2*u(x,t)^2*diff(
Gamma(x,t),x)*diff(u(x,t),x)*d*epsilon*eta-Gamma(x,t)^2*u(x,t)^2*diff(Gamma(x,t),x)*diff(u(x,t),x)*d*epsilon*zeta-2*Gamma(x,t)^4*u(x,t)^2*diff(Gamma(
x,t),t)*diff(u(x,t),t)*d*epsilon*eta-4*Gamma(x,t)^2*u(x,t)^2*diff(Gamma(x,t),t)*diff(u(x,t),t)*d*epsilon*eta+2*u(x,t)*Gamma(x,t)^4*diff(Gamma(x,t),x)
*diff(u(x,t),t)*d*epsilon*eta-u(x,t)*Gamma(x,t)^2*diff(Gamma(x,t),x)*diff(u(x,t),t)*d*epsilon*zeta+2*u(x,t)*Gamma(x,t)^4*diff(u(x,t),x)*diff(Gamma(x,
t),t)*d*epsilon*eta-7*u(x,t)*Gamma(x,t)^2*diff(Gamma(x,t),x)*diff(u(x,t),t)*d*epsilon*eta-7*u(x,t)*Gamma(x,t)^2*diff(u(x,t),x)*diff(Gamma(x,t),t)*d*
epsilon*eta-u(x,t)*Gamma(x,t)^2*diff(u(x,t),x)*diff(Gamma(x,t),t)*d*epsilon*zeta-2*Gamma(x,t)^4*u(x,t)^4*diff(Gamma(x,t),x)*diff(u(x,t),x)*d*epsilon*
eta-4*Gamma(x,t)^5*u(x,t)^2*diff(u(x,t),x)*diff(u(x,t),t)*d*epsilon*eta-2*Gamma(x,t)^4*u(x,t)^3*diff(Gamma(x,t),x)*diff(u(x,t),t)*d*epsilon*eta+diff(
P(x,t),x)*d) = 1/ee^2/temp(x,t)^2*(AA*(diff(n(x,t),x)+epsilon*d1*d2*diff(diff(diff(n(x,t),x),x),x))*(AA*Gamma(x,t)*u(x,t)*temp(x,t)^2*diff(diff(diff(
n(x,t),x),x),x)*d1*d2*epsilon^2*sigma_Q+AA*Gamma(x,t)*u(x,t)*temp(x,t)^2*diff(n(x,t),x)*epsilon*sigma_Q+epsilon*sigma_Q*Gamma(x,t)^2*u(x,t)*diff(
chempot(x,t),x)*temp(x,t)*ee-epsilon*sigma_Q*Gamma(x,t)^2*u(x,t)*chempot(x,t)*diff(temp(x,t),x)*ee+Gamma(x,t)^2*temp(x,t)*diff(chempot(x,t),t)*ee*
epsilon*sigma_Q-Gamma(x,t)^2*chempot(x,t)*diff(temp(x,t),t)*ee*epsilon*sigma_Q+ee^2*n(x,t)*Gamma(x,t)*temp(x,t)^2-epsilon*sigma_Q*diff(chempot(x,t),t
)*temp(x,t)*ee+epsilon*sigma_Q*chempot(x,t)*diff(temp(x,t),t)*ee)-u(x,t)*AA*(diff(n(x,t),x)+epsilon*d1*d2*diff(diff(diff(n(x,t),x),x),x))*(AA*Gamma(x
,t)*temp(x,t)^2*diff(diff(diff(n(x,t),x),x),x)*d1*d2*epsilon^2*sigma_Q+Gamma(x,t)^2*u(x,t)^2*temp(x,t)*diff(chempot(x,t),x)*ee*epsilon*sigma_Q-Gamma(
x,t)^2*u(x,t)^2*chempot(x,t)*diff(temp(x,t),x)*ee*epsilon*sigma_Q+epsilon*sigma_Q*Gamma(x,t)^2*u(x,t)*diff(chempot(x,t),t)*temp(x,t)*ee-epsilon*
sigma_Q*Gamma(x,t)^2*u(x,t)*chempot(x,t)*diff(temp(x,t),t)*ee+AA*Gamma(x,t)*temp(x,t)^2*diff(n(x,t),x)*epsilon*sigma_Q+ee^2*n(x,t)*Gamma(x,t)*u(x,t)*
temp(x,t)^2+epsilon*sigma_Q*diff(chempot(x,t),x)*temp(x,t)*ee-epsilon*sigma_Q*chempot(x,t)*diff(temp(x,t),x)*ee))]:


cleaner_PDES := [
diff(-ee*n(x,t)*Gamma(x,t),t)+diff(-ee*n(x,t)*u(x,t)*Gamma(x,t),x) = 0,
diff(Gamma(x,t)^2*(e(x,t)+P(x,t)),t)+diff(Gamma(x,t)^2*u(x,t)*(e(x,t)+P(x,t)),x)-diff(P(x,t),t)=Gamma(x,t)*(-ee*n(x,t))*u(x,t)*E(x,t),
Gamma(x,t)^2*(e(x,t)+P(x,t))*(diff(u(x,t),t)+u(x,t)*diff(u(x,t),x))+(u(x,t)*diff(P(x,t),t)+diff(P(x,t),x))=Gamma(x,t)*(-ee*n(x,t))*(E(x,t)-u(x,t)^2*E(x,t))]:

cleaner_PDES := eval(%,
{E=((x,t)->AA/(-ee)*(diff(n(x,t),x)+d1*d2*epsilon*diff(n(x,t),x,x,x)))}):

# Remove dissipation
eval(PDEs, {sigma_Q = 0, eta=0, zeta=0}):

expand(% - cleaner_PDES):

CodeTools:-Test(%, [0,0,0], label="Verify form of PDEs", quiet=true):

# Insert definition of chempot_on_temp
Gamma = unapply(1/sqrt(1-u(x,t)^2),x,t):
PDEs := eval(PDEs,%):

# AA:=4*Pi*ee^2*d1*d2/kappa/(d1+d2):

# Dirac fluid
#PDEs := eval(PDEs, {e = ((t,x) -> d*P(t,x))}):

ind_vars := {x}:

pdes, IndDefs, DepDefs, new_ind_vars := MultipleScales:-GenEqns(PDEs,
  e_order, ':-scales'=t, ':-scales_order'=t_num,
  ':-leading_order_eqs'=leading_order_eqs, ':-ind_vars'=ind_vars)[1..4]:

return pdes:

# Generate time scales
ts := op(MultipleScales:-IndName(
  MultipleScales:-IndGen(t, t_num))):

# Create constraints
constraints := {`PC__1,1` <> 0, `PS__1,1` = 0}:

# Define trial functions
unassign('l','multiplier'):
trial_functions := {}:
multiplier:=0:
for j from leading_order_eqs to e_order do
  multiplier := multiplier + 1:

  cat(`Pcons__`,j)+
  add(cat(`PC__`,j,`,`,l)*cos(l*(x+tau(ts))),l=1..multiplier)+
  add(cat(`PS__`,j,`,`,l)*sin(l*(x+tau(ts))),l=1..multiplier):
  convert(%,expsincos):
  trial_functions := trial_functions union {cat(P__,j)(ts,x) = %}:

  cat(`ucons__`,j)+
  add(cat(`uC__`,j,`,`,l)*cos(l*(x+tau(ts))),l=1..multiplier)+
  add(cat(`uS__`,j,`,`,l)*sin(l*(x+tau(ts))),l=1..multiplier):
  convert(%,expsincos):
  trial_functions := trial_functions union {cat(u__,j)(ts,x) = %}:

  cat(`ncons__`,j)+
  add(cat(`nC__`,j,`,`,l)*cos(l*(x+tau(ts))),l=1..multiplier)+
  add(cat(`nS__`,j,`,`,l)*sin(l*(x+tau(ts))),l=1..multiplier):
  convert(%,expsincos):
  trial_functions := trial_functions union {cat(n__,j)(ts,x) = %}:
end do:
trial_functions := remove((x,y) -> member(lhs(x),y), trial_functions,
  {P__0(ts,x),u__0(ts,x),n__0(ts,x)}):
trial_functions := trial_functions union {P__0(ts,x) = P0, u__0(ts,x)=0,
  n__0(ts,x) = n0}:

orth_basis := {}:
multiplier:=0:
# Generate orthogonal basis
for j from leading_order_eqs to e_order do
  multiplier := multiplier + 1:
  orth_basis := orth_basis union
    {seq(cos(j*tau(ts)),j=1..multiplier),
     seq(sin(j*tau(ts)),j=1..multiplier)}:
end do:
# Add constant
unit := t -> 1:
orth_basis := orth_basis union {'unit'(tau(ts))}:

# Generate initial conditions
tsZero := seq(0,j=0..t_num-1):
ICs := {}:
for j from leading_order_eqs to e_order do
  # Initial velocities (with respect to t__0)
  ICs := ICs union {D[1](cat(y__,j))(tsZero)=0}:
end do:
# Change leading order IC
ICs := ICs minus {cat(y__,leading_order_eqs)(tsZero)=0}:
# The Graphene oscillator has a unique limit cycle; since
# Poincare-Lindstedt can only find the limit cycles, we won't specify
# the initial position, y__0(tsZero)
ICs := {}:

const := {d, d1, d2, ee, P0, n0, kappa}:
exclude_vars := {tau(ts)}:
ind_vars := {x}:

assumptions := {}:

# Change from Poincare-Lindstedt to method of multiple scales (except
# for leading order, as they are equivalent)
if MMS and e_order-leading_order_eqs > 0 then
   # Determine all constants
  constantsToReplace := indets(trial_functions, 'assignable'(name)) minus
    const minus {ts}:
  # Replace constants with slow-time-dependent functions
  trial_functions := subsindets(trial_functions, {map(identical,
    constantsToReplace)}, x -> x(ts[2])):
  constraints := subsindets(constraints, {map(identical,
    constantsToReplace)}, x -> x(ts[2])):

  # For method of multiple scales, we cannot apply ICs to highest order
  # solution
  ICs := remove((x,y) -> has(lhs(x),y), ICs, cat(y__,e_order)):
end if:

# Solve equations
MultipleScales:-CompleteSystem(PDEs, e_order,
  trial_functions, orth_basis, ':-scales'=t,
  ':-leading_order_eqs'=leading_order_eqs, ':-const'=const,
  'constraints'=constraints, ':-ind_vars'=ind_vars,
  'exclude_vars'=exclude_vars, 'ICs'=ICs, ':-assumptions'=assumptions,
  'extract_type'="innerProduct",
  'scales_order'=t_num):

return %:

end proc:

end module:

local Latex := proc(eq::equation)
  convert(eq,diff):
  latex(%):
  printf(`\\\\\n`):
end proc:

Graphene:-Graphene(2, 't_num'=2):
pdes := %:

# Equilibrium Solution
eval(pdes, {
  n__0 = ((x,t0,t1) -> n0),
  P__0 = ((x,t0,t1) -> P0),
  e__0 = ((x,t0,t1) -> e0),
  u__0 = 0,
  chempot__0 = ((x,t0,t1) -> mu0),
  temp__0 = ((x,t0,t1) -> T0)
}):

## First-order
# Solutions
eval(%, {
  n__1 = ((x,t0,t1) -> n0/(e0+P0)*e__1(x,t0,t1)),
  u__1 = ((x,t0,t1) -> v0/(e0+P0)*e__1(x,t0,t1))
}):

# Dirac solution
eval(%, {
  e0 = P0*d,
  e__1 = ((x,t0,t1) -> P__1(x,t0,t1)*d),
  e__2 = ((x,t0,t1) -> P__2(x,t0,t1)*d)
}):

# Travelling wave solutions
eval(%, {
  P__1 = ((x,t0,t1) -> P1(x-v0*t0-v1*t1)),
  P__2 = ((x,t0,t1) -> P2(x-v0*t0-v1*t1)),
  chempot__1 = ((x,t0,t1) -> mu1(x-v0*t0-v1*t1)),
  temp__1 = ((x,t0,t1) -> T1(x-v0*t0-v1*t1)),
  u__2 = ((x,t0,t1) -> u2(x-v0*t0-v1*t1)),
  n__2 = ((x,t0,t1) -> n2(x-v0*t0-v1*t1))
}):

# Velocity solution
eval(%, {
  v0 = 1/sqrt(d)*sqrt(1-d*AA*n0^2/P0/(d+1))
}):

## Second-order

# Move to lhs
map2(map,x -> lhs(x) - rhs(x) = 0, %):

# Only consider third-order equation
%[2]:

# Remove higher order terms
-AA*n0*d*%[1]/(-ee) + v0*d*%[3] + %[2]:

# Velocity solution
eval(%, {
  v0 = 1/sqrt(d)*sqrt(1-d*AA*n0^2/P0/(d+1))
}):

# Convert pressure to density
eval(%, P1 = (x->(d+1)/d/n0*P0*n1(x))):

# Thermodynamic relations
eval(%, {
  mu1 = (x -> n1(x)*Pi/4/ln(2)),
  T1 = (x -> n1(x)*Pi*P0*(d+1)/9/d/n0/Zeta(3))
}):

# Simplify
expand(%):
simplify(%):
%/(-2)*(d+1)^3*P0^3:#/sqrt(d)/sqrt((P0*(d+1)-d*AA*n0^2)/P0/(d+1)):
result := subs((-sqrt((P0*(d+1)-d*AA*n0^2)/P0/(d+1))*t__0+(-t__1*v1 +
  x)*sqrt(d))/sqrt(d)=X,%):
expand(lhs(%)):
result := simplify(%):

## Cleaner form of solution
1/2*AA*v0*d*(d+1)^3*P0^3*n0*d1*d2*D[1,1,1](n1)(X) +
  v0^2*P0^4*(d+1)^4*d*v1*D(n1)(X)/n0 +
  v0*(d+1)^2*P0^2/d/n0^2*(AA^2*n0^4*d^2/2+1/2*AA*P0*n0^2*d*(3*d-4)*(d+1)+P0^2*(d+1)*(1-d^2))*n1(X)*D(n1)(X)
  +AA*d*n0*sigma_Q/ee*(Pi/4/ln(2)/T0-mu0*Pi*P0*(d+1)/T0^2/9/Zeta(3)/n0/d+AA/ee)*D[1,1](n1)(X)*P0^3*(d+1)^3/2
  +v0^2/n0*(zeta/(d-1)+2*eta/d)*D[1,1](n1)(X)*(d-1)*d*P0^3*(d+1)^3/2:
expand(%):
simplify(%):
compat := %:

# Verify cleaner form is equivalent
eval(compat, {
  v0 = 1/sqrt(d)*sqrt(1-d*AA*n0^2/P0/(d+1))
}):
simplify(expand(%)):
CodeTools:-Test(result, %, label="Produced solution equivalent to cleaner form", quiet=true):

# General form of solution to KdV
#KdV := 0 = A*D(f)(x) + B*f(x)*D(f)(x) - C*D[1,1,1](f)(x):
#f(x) = -3*A/B*sech(sqrt(A/C)/2*x)^2:
#verify(pdetest(%, KdV),0):

# General form of solution to KdV Burgers
# KdVBurgers := A*D(f)(x) + B*f(x)*D(f)(x) + C*D[1,1,1](f)(x) + G*D[1,1](f)(x):
#A := -6*G^2/25/C:
#A*diff(f(x,t),x) + B*diff(f(x,t),x)*f(x,t) + G* diff(f(x,t),x,x) +
#C*diff(f(x,t),x,x,x) = 0:
#verify(pdetest(f(x,t) = 3*G^2/25/B/C*(sech(-G/10/C*(x-6*G^2/25/C*t))^2 -
#2*tanh(-G/10/C*(x+A*t)) + 2), %));

# Generate solution
{A = v0^2*P0^4*(d+1)^4*d*v1/n0,
B = v0*(d+1)^2*P0^2/d/n0^2*(AA^2*n0^4*d^2/2+1/2*AA*P0*n0^2*d*(3*d-4)*(d+1)+P0^2*(d+1)*(1-d^2))/A,
C = 1/2*AA*v0*d*(d+1)^3*P0^3*n0*d1*d2/A,
G = AA*d*n0*sigma_Q/ee*(Pi/4/ln(2)/T0-mu0*Pi*P0*(d+1)/T0^2/9/Zeta(3)/n0/d+AA/ee)*P0^3*(d+1)^3/2/A}:
# Verify 6/25*G^2/C/A
CodeTools:-Test(eval(1-6/25*G^2/C/A,%),0,label="Solvability Condition");
sol := eval(n(X) = 3*G^2/25/B/C*(sech(-G/10/C*X)^2 - 2*tanh(-G/10/C*X) + 2), %);

# Verify solution
odetest(n1(X) = sol, compat):
CodeTools:-Test(%, 0, label="Verify Soliton Solution", quiet=true):

# Show soliton
print(`Soliton Solution`):
print(sol):
