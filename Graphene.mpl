#!/home/tzdyrski/bin/maple -q
#
# Solves the Van der Pol oscillator using the method of multiple scales.
#
# Written for Maple 2018
# Thomas Zdyrski (tzdyrski@ucsd.edu)
# 14 April 2018

## Define PDE
#PDE :=
#  C*D[1,1,1](n1)(r,t)
#  +A*D[2](n1)(r,t)
#  +B*n1(r,t)*D[1](n1)(r,t)
#  +Disp*D[1,1](n1)(r,t):
#
### Remove dissipation
##eval(%, Disp=0):
#
### Use nice values
##parameters := {A=1,B=-1,C=1,Disp=-1}:
#
## Use realistic values
#parameters := {A=2.0,B=-0.83,C=1.4,Disp=-0.27}:
#
### Add steady, dissipationless ICs matching derivation
##ICs := {n1(r,0) = signum(B)*sech(sqrt(abs(B)/12/C)*r)^2,
##  n1(-10,t)=n1(10,t), D[1](n1)(-10,t)=D[1](n1)(10,t), D[1,1](n1)(-10,t)=D[1,1](n1)(10,t)}:
#
## Add steady, dissipationless ICs normalized to unit width
#ICs := {n1(r,0) = 12*C/B*sech(r)^2,
#  n1(-10,t)=n1(10,t), D[1](n1)(-10,t)=D[1](n1)(10,t), D[1,1](n1)(-10,t)=D[1,1](n1)(10,t)}:
#
## Eval PDE and ICs with parameters
#PDE := eval(PDE, parameters):
#ICs := eval(ICs, parameters):
#
## Solve PDE
#pds:=pdsolve(PDE, ICs, numeric, spacestep=1/256, timestep=1/60):
#
## Output to file
#plotsetup(ps,plotoutput="plot.ps",plotoptions="color"):
#
## Plot 3d mesh
#pds:-plot3d(t=0..1,r=-3..3,axes=boxed):
#plots[display](%);
#
## Generate and display plots at different times
#p1:=pds:-plot(t=0.0, numpoints=100, color=red):
#plots[display](p1);
#p2:=pds:-plot(t=0.2, numpoints=100, color=blue):
#plots[display](p2);
#p3:=pds:-plot(t=0.4, numpoints=100, color=green):
#plots[display](p3);
#p4:=pds:-plot(t=0.6, numpoints=100, color=purple):
#plots[display](p4);
#
#
## Display different times on a single plot
#plots[display]({p1,p2,p3,p4}, title=`Density profile at t=0,0.2,0.4,0.6`);
#
#
## Define number of points per unit length
#ppu:=5:
#
## Generate function n and sample entropy divergence ($\partial_{\mu}s^{\mu} = (\partial_x n)^2$)
#N := subs(pds:-value(output = listprocedure), n1(r,t)):
#entropy_div := ((r,t) -> (256*(N(r+1/125,t) - N(r-1/125,t)))^2)/350:
#int_entropy_div := (t -> add(entropy_div(1/(ppu+0.01)*j, t),
#  j=ppu*(-10)..ppu*(10))):
#
## Plot entropy divergence vs x and t surface plot
#A := Array([seq([seq(entropy_div(1/(ppu+0.01)*j, (1/20)*k), j =
#  ppu*(-10)..ppu*10)], k = 0 ..  20)],datatype=float[8]):
#plots[surfdata](A, axes=box);
#
## Plot density and entropy divergence at different times
#plot_list := []:
#for time_t in [0.1,0.6,1.2] do
#  plot(entropy_div(r,time_t),r=-10..10, color="green"):
#  plot_list := [op(plot_list), %]:
#  plot(N(r,time_t),r=-10..10, color="red"):
#  plot_list := [op(plot_list), %]:
#end do:
#
#plots[display](plot_list);
#
## Plot integrated entropy divergence
#plot(int_entropy_div(t),t=0.1..2):
#plots[display](%);
#
#quit:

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
#A[~mu]=[0,0,0,phi(X)]}:
#Define(op(%)):
#
## AA:=4*Pi*ee^2*d1*d2/kappa/(d1+d2):
## hbar = v_F = k_e = k_B = 1
#
## Define F after A is defined (since it involves derivatives)
#F[mu,nu]=d_[mu](A[nu]) - d_[nu](A[mu]):
#Define(%):
#
#Proj[mu,nu]=g_[mu,nu]+U[mu].U[nu]:
#Define(%):
#
##{J[~mu]=-ee*n(X)*U[~mu],
##T[~mu,~nu]=(e(X) + P(X))*U[~mu]*U[~nu] + P(X)*g_[~mu,~nu]}:
#{J[~mu]=-ee*n(X)*U[~mu] + 1/ee*sigma_Q*Proj[~mu,~nu].(temp(X)*d_[nu]((chempot_on_temp(X)))
#  + ee*F[nu,rho].U[~rho]),
#T[~mu,~nu]=(e(X) + P(X))*U[~mu]*U[~nu] + P(X)*g_[~mu,~nu] -
#  eta.Proj[~mu,~rho].Proj[~nu,~sigma].(d_[rho](U[sigma]) +
#  d_[sigma](U[rho]) -2/d*g_[rho,sigma].d_[alpha](U[~alpha])) -
#  zeta*Proj[~mu,~nu].d_[alpha](U[~alpha])}:
#Define(op(%)):
#
#Define( S[~mu]=[s(X),0,0,0]):
#
## Define equations
#PDEs := [
#d_[mu](J[~mu])/(-ee)=0,
#d_[mu](T[~0,~mu]) = F[~0,~mu].J[mu],
#d_[mu](T[~i,~mu]) = F[~i,~mu].J[mu],
#d_[mu](S[~mu](X))=-(J[~nu]+ee*n(X)*U[~nu]).(-1/ee*temp(X)*d_[nu](chempot_on_temp(X))-F[nu,alpha].U[~alpha])/temp(X) - (T[~mu,~nu]-(e(X) + P(X))*U[~mu]*U[~nu] - P(X)*g_[~mu,~nu]).d_[nu](U[mu])/temp(X)
#]:
#
## Sum over indices
#PDEs := SumOverRepeatedIndices(%):
#
## Re-write momentum equation using energy equation
#eval(PDEs[3], ~i=1):
#Expand(% - u(X)*PDEs[2]):
#
## Re-combine into PDE system
#PDEs := [op([1..2],PDEs),%,PDEs[4]]:
#
## Put in factors of epsilon
## m=-1,p=q=0,sigma_Q=1,eta=1 (see writeup)
#PDEs := eval(convert(PDEs,diff), {
#  n(X) = epsilon^(0)*n(X),
#  u(X) = u(X), # Note: u_0(X) = u_0 ~ 1, but u_1(X) ~ epsilon as expected
#  e(X) = epsilon^(0)*e(X),
#  P(X) = epsilon^(0)*P(X),
#  chempot_on_temp(X) = epsilon^(-1/2)*chempot_on_temp(X),
#  temp(X) = epsilon^(1/2)*temp(X),
#  AA = epsilon^(0)*AA, # O(AA) = O(d_i)*O(AA=4\pi/\kappa from notes)
#  phi(X) = epsilon^(0)*phi(X), # O(phi) = O(n)*O(AA) = O(n)*O(d_i)*O(AA=4\pi/\kappa from notes)
#  ':-diff' = ((f,dt) -> epsilon^(1)*':-diff'(f,dt)),
#  s(X) = epsilon^(3/2)*s(X),
#  sigma_Q = epsilon^(0)*sigma_Q,
#  eta = epsilon^(0)*eta,
#  zeta = epsilon^(0)*zeta
#}):
#
## Remove common factors of epsilon
#PDEs := expand([
#  PDEs[1]*epsilon^(-1),
#  PDEs[2]*epsilon^(-1),
#  PDEs[3]*epsilon^(-1),
#  PDEs[4]*epsilon^(-3/2)
#  ]):
#
## Check that we've correctly remove common factors of epsilon
#map(ldegree,map(x->lhs(x)-rhs(x),PDEs),epsilon);
#
#alias('X'=X):
#
## Make u, n, P, e, Gamma, chempot, and temp independent of x2, x3
#Gamma := unapply(GGamma(x1,x4),X):
#u := unapply(uu(x1,x4),X):
#n := unapply(nn(x1,x4),X):
#P := unapply(PP(x1,x4),X):
#e := unapply(EE(x1,x4),X):
#phi := unapply(Phi(x1,x4),X):
#chempot_on_temp := unapply(Chempot_on_temp(x1,x4),X):
#temp := unapply(Temp(x1,x4),X):
#s := unapply(ss(x1,x4),X):
#PDEs := PDEs:
#unassign('Gamma','u','n','P','e','phi','chempot_on_temp','temp','s'):
#
## Replace temporary names
#PDEs :=
#subs({GGamma=Gamma,uu=u,nn=n,PP=P,EE=e,Phi=phi,Chempot_on_temp=chempot_on_temp,Temp=temp,ss=s},%):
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
  entropy_div,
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
[-1/ee^2*epsilon*temp(x,t)*u(x,t)^2*Gamma(x,t)^2*diff(diff(chempot_on_temp(x,t),x),x)*sigma_Q-2/ee^2*epsilon*temp(x,t)*u(x,t)*Gamma(x,t)^2*diff(diff(
chempot_on_temp(x,t),t),x)*sigma_Q-1/ee^2*epsilon*diff(u(x,t),t)*temp(x,t)*diff(chempot_on_temp(x,t),x)*Gamma(x,t)^2*sigma_Q-2/ee^2*epsilon*diff(
Gamma(x,t),t)*temp(x,t)*diff(chempot_on_temp(x,t),t)*Gamma(x,t)*sigma_Q-1/ee^2*epsilon*diff(u(x,t),x)*temp(x,t)*diff(chempot_on_temp(x,t),t)*Gamma(x,
t)^2*sigma_Q-1/ee^2*epsilon*u(x,t)^2*diff(chempot_on_temp(x,t),x)*Gamma(x,t)^2*diff(temp(x,t),x)*sigma_Q-1/ee^2*epsilon*u(x,t)*diff(chempot_on_temp(x
,t),t)*Gamma(x,t)^2*diff(temp(x,t),x)*sigma_Q-1/ee^2*epsilon*u(x,t)*diff(chempot_on_temp(x,t),x)*Gamma(x,t)^2*diff(temp(x,t),t)*sigma_Q+1/ee*epsilon*
u(x,t)*Gamma(x,t)*diff(diff(phi(x,t),t),x)*sigma_Q-1/ee^2*epsilon*diff(chempot_on_temp(x,t),t)*Gamma(x,t)^2*diff(temp(x,t),t)*sigma_Q+1/ee*epsilon*
diff(Gamma(x,t),t)*u(x,t)*diff(phi(x,t),x)*sigma_Q+1/ee*epsilon*diff(u(x,t),t)*diff(phi(x,t),x)*Gamma(x,t)*sigma_Q-1/ee^2*epsilon*temp(x,t)*Gamma(x,t
)^2*diff(diff(chempot_on_temp(x,t),t),t)*sigma_Q+n(x,t)*Gamma(x,t)*diff(u(x,t),x)+n(x,t)*diff(Gamma(x,t),x)*u(x,t)+diff(n(x,t),x)*Gamma(x,t)*u(x,t)-2
/ee^2*epsilon*diff(Gamma(x,t),t)*temp(x,t)*u(x,t)*diff(chempot_on_temp(x,t),x)*Gamma(x,t)*sigma_Q-2/ee^2*epsilon*diff(u(x,t),x)*temp(x,t)*u(x,t)*diff
(chempot_on_temp(x,t),x)*Gamma(x,t)^2*sigma_Q-2/ee^2*epsilon*diff(Gamma(x,t),x)*temp(x,t)*u(x,t)^2*diff(chempot_on_temp(x,t),x)*Gamma(x,t)*sigma_Q-2/
ee^2*epsilon*diff(Gamma(x,t),x)*temp(x,t)*u(x,t)*diff(chempot_on_temp(x,t),t)*Gamma(x,t)*sigma_Q+diff(n(x,t),t)*Gamma(x,t)+n(x,t)*diff(Gamma(x,t),t)+
1/ee^2*epsilon*temp(x,t)*diff(diff(chempot_on_temp(x,t),t),t)*sigma_Q-1/ee^2*epsilon*temp(x,t)*diff(diff(chempot_on_temp(x,t),x),x)*sigma_Q+1/ee*
epsilon*Gamma(x,t)*diff(diff(phi(x,t),x),x)*sigma_Q+1/ee^2*epsilon*diff(chempot_on_temp(x,t),t)*diff(temp(x,t),t)*sigma_Q-1/ee^2*epsilon*diff(
chempot_on_temp(x,t),x)*diff(temp(x,t),x)*sigma_Q+1/ee*epsilon*diff(Gamma(x,t),x)*diff(phi(x,t),x)*sigma_Q = 0, 16/d*epsilon*diff(u(x,t),x)*diff(
Gamma(x,t),t)*u(x,t)^2*Gamma(x,t)^4*eta-14/d*epsilon*diff(Gamma(x,t),x)*diff(u(x,t),x)*u(x,t)*Gamma(x,t)^4*eta-16/d*epsilon*diff(Gamma(x,t),x)*diff(
Gamma(x,t),t)*u(x,t)*Gamma(x,t)^3*eta+20/d*epsilon*diff(Gamma(x,t),x)*diff(u(x,t),x)*u(x,t)*Gamma(x,t)^2*eta+16/d*epsilon*diff(Gamma(x,t),x)*diff(
Gamma(x,t),t)*u(x,t)*Gamma(x,t)*eta+18/d*epsilon*diff(Gamma(x,t),x)*diff(u(x,t),x)*u(x,t)^3*Gamma(x,t)^4*eta+6/d*epsilon*diff(Gamma(x,t),x)*diff(u(x,
t),t)*u(x,t)^2*Gamma(x,t)^4*eta+4/d*epsilon*diff(u(x,t),x)*diff(u(x,t),t)*u(x,t)*Gamma(x,t)^5*eta+4/d*epsilon*diff(Gamma(x,t),t)*diff(u(x,t),t)*u(x,t
)*Gamma(x,t)^4*eta+16/d*epsilon*diff(Gamma(x,t),x)*diff(Gamma(x,t),t)*u(x,t)^3*Gamma(x,t)^3*eta-4*epsilon*diff(Gamma(x,t),x)*diff(Gamma(x,t),t)*u(x,t
)*Gamma(x,t)*zeta-14*epsilon*diff(Gamma(x,t),t)*diff(u(x,t),t)*u(x,t)*Gamma(x,t)^4*eta+10*epsilon*diff(Gamma(x,t),t)*diff(u(x,t),t)*u(x,t)*Gamma(x,t)
^2*eta-18*epsilon*diff(Gamma(x,t),x)*diff(u(x,t),x)*u(x,t)^3*Gamma(x,t)^4*eta-16*epsilon*diff(Gamma(x,t),x)*diff(Gamma(x,t),t)*u(x,t)^3*Gamma(x,t)^3*
eta-16*epsilon*diff(Gamma(x,t),x)*diff(u(x,t),t)*u(x,t)^2*Gamma(x,t)^4*eta-16*epsilon*diff(u(x,t),x)*diff(Gamma(x,t),t)*u(x,t)^2*Gamma(x,t)^4*eta-8*
epsilon*diff(u(x,t),x)*diff(u(x,t),t)*u(x,t)*Gamma(x,t)^5*eta+4*epsilon*diff(Gamma(x,t),x)*diff(u(x,t),x)*u(x,t)*Gamma(x,t)^4*eta+2*epsilon*diff(
Gamma(x,t),x)*diff(Gamma(x,t),t)*u(x,t)^3*Gamma(x,t)*eta+16*epsilon*diff(Gamma(x,t),x)*diff(Gamma(x,t),t)*u(x,t)*Gamma(x,t)^3*eta+3*epsilon*diff(
Gamma(x,t),x)*diff(u(x,t),t)*u(x,t)^2*Gamma(x,t)^2*eta+3*epsilon*diff(u(x,t),x)*diff(Gamma(x,t),t)*u(x,t)^2*Gamma(x,t)^2*eta+2*epsilon*diff(u(x,t),x)
*diff(u(x,t),t)*u(x,t)*Gamma(x,t)^3*eta-12*epsilon*diff(Gamma(x,t),x)*diff(u(x,t),x)*u(x,t)*Gamma(x,t)^2*eta-10*epsilon*diff(Gamma(x,t),x)*diff(Gamma
(x,t),t)*u(x,t)*Gamma(x,t)*eta-12/d*epsilon*diff(u(x,t),x)*diff(Gamma(x,t),t)*Gamma(x,t)^4*eta+16/d*epsilon*diff(u(x,t),x)*diff(Gamma(x,t),t)*Gamma(x
,t)^2*eta-2/d*epsilon*diff(Gamma(x,t),x)*diff(u(x,t),t)*Gamma(x,t)^4*eta+4/d*epsilon*diff(Gamma(x,t),x)*diff(u(x,t),t)*Gamma(x,t)^2*eta+8/d*epsilon*
diff(Gamma(x,t),x)^2*u(x,t)^4*Gamma(x,t)^3*eta+6/d*epsilon*diff(u(x,t),x)^2*u(x,t)^2*Gamma(x,t)^5*eta-8/d*epsilon*diff(Gamma(x,t),x)^2*u(x,t)^2*Gamma
(x,t)^3*eta+8/d*epsilon*diff(Gamma(x,t),x)^2*u(x,t)^2*Gamma(x,t)*eta+8/d*epsilon*diff(diff(Gamma(x,t),t),x)*u(x,t)*Gamma(x,t)^2*eta+2/d*epsilon*diff(
diff(u(x,t),t),x)*u(x,t)^2*Gamma(x,t)^5*eta+2/d*epsilon*diff(diff(Gamma(x,t),t),t)*u(x,t)^2*Gamma(x,t)^4*eta+2/d*epsilon*diff(diff(Gamma(x,t),x),x)*u
(x,t)^4*Gamma(x,t)^4*eta+2/d*epsilon*diff(diff(u(x,t),x),x)*u(x,t)^3*Gamma(x,t)^5*eta+4/d*epsilon*diff(diff(Gamma(x,t),t),x)*u(x,t)^3*Gamma(x,t)^4*
eta-2/d*epsilon*diff(diff(Gamma(x,t),x),x)*u(x,t)^2*Gamma(x,t)^4*eta-2/d*epsilon*diff(diff(u(x,t),x),x)*u(x,t)*Gamma(x,t)^5*eta-4/d*epsilon*diff(diff
(Gamma(x,t),t),x)*u(x,t)*Gamma(x,t)^4*eta+4/d*epsilon*diff(diff(Gamma(x,t),x),x)*u(x,t)^2*Gamma(x,t)^2*eta+4/d*epsilon*diff(diff(u(x,t),x),x)*u(x,t)*
Gamma(x,t)^3*eta+8/d*epsilon*diff(Gamma(x,t),t)^2*u(x,t)^2*Gamma(x,t)^3*eta-5*epsilon*diff(Gamma(x,t),x)*diff(u(x,t),x)*u(x,t)*Gamma(x,t)^2*zeta+diff
(P(x,t),x)*u(x,t)*Gamma(x,t)^2-epsilon*diff(diff(Gamma(x,t),x),x)*eta+diff(u(x,t),x)*P(x,t)*Gamma(x,t)^2+diff(e(x,t),x)*u(x,t)*Gamma(x,t)^2+2*diff(
Gamma(x,t),t)*e(x,t)*Gamma(x,t)+diff(u(x,t),x)*e(x,t)*Gamma(x,t)^2+2*diff(Gamma(x,t),t)*P(x,t)*Gamma(x,t)+epsilon*diff(diff(Gamma(x,t),t),t)*zeta+2*
epsilon*diff(diff(Gamma(x,t),t),t)*eta-epsilon*diff(diff(Gamma(x,t),t),t)*Gamma(x,t)^2*zeta+epsilon*diff(diff(Gamma(x,t),t),x)*u(x,t)*zeta+epsilon*
diff(diff(u(x,t),t),x)*Gamma(x,t)*zeta-2/d*epsilon*diff(diff(Gamma(x,t),t),t)*eta+2*diff(Gamma(x,t),x)*e(x,t)*u(x,t)*Gamma(x,t)+2*diff(Gamma(x,t),x)*
P(x,t)*u(x,t)*Gamma(x,t)+2*epsilon*diff(Gamma(x,t),x)^2*Gamma(x,t)*eta-epsilon*diff(u(x,t),x)^2*Gamma(x,t)^3*zeta-2*epsilon*diff(u(x,t),t)^2*Gamma(x,
t)^5*eta+8*epsilon*diff(Gamma(x,t),t)^2*Gamma(x,t)^3*eta+2*epsilon*diff(u(x,t),t)^2*Gamma(x,t)^3*eta-8*epsilon*diff(Gamma(x,t),t)^2*Gamma(x,t)*eta-2*
epsilon*diff(Gamma(x,t),t)^2*Gamma(x,t)*zeta+epsilon*diff(Gamma(x,t),x)*diff(u(x,t),t)*zeta+epsilon*diff(u(x,t),x)*diff(Gamma(x,t),t)*zeta+epsilon*
diff(Gamma(x,t),x)*diff(u(x,t),t)*eta+epsilon*diff(u(x,t),x)*diff(Gamma(x,t),t)*eta-2*epsilon*diff(u(x,t),x)^2*Gamma(x,t)^3*eta-epsilon*diff(diff(u(x
,t),t),x)*Gamma(x,t)^3*eta+epsilon*diff(diff(Gamma(x,t),x),x)*Gamma(x,t)^2*eta+epsilon*diff(diff(Gamma(x,t),t),x)*u(x,t)*eta+epsilon*diff(diff(u(x,t)
,t),x)*Gamma(x,t)*eta+2*epsilon*diff(diff(Gamma(x,t),t),t)*Gamma(x,t)^4*eta-4*epsilon*diff(diff(Gamma(x,t),t),t)*Gamma(x,t)^2*eta-epsilon*diff(diff(u
(x,t),t),x)*Gamma(x,t)^3*zeta-epsilon*diff(diff(Gamma(x,t),x),x)*u(x,t)^2*Gamma(x,t)^2*zeta-epsilon*diff(diff(u(x,t),x),x)*u(x,t)*Gamma(x,t)^3*zeta-2
*epsilon*diff(diff(Gamma(x,t),t),x)*u(x,t)*Gamma(x,t)^2*zeta+2*epsilon*diff(Gamma(x,t),x)*diff(u(x,t),t)*Gamma(x,t)^4*eta-epsilon*diff(Gamma(x,t),x)*
diff(u(x,t),t)*Gamma(x,t)^2*zeta+2*epsilon*diff(u(x,t),x)*diff(Gamma(x,t),t)*Gamma(x,t)^4*eta-5*epsilon*diff(Gamma(x,t),x)*diff(u(x,t),t)*Gamma(x,t)^
2*eta+diff(e(x,t),t)*Gamma(x,t)^2+diff(P(x,t),t)*Gamma(x,t)^2-diff(P(x,t),t)-2/d*epsilon*diff(Gamma(x,t),x)*diff(u(x,t),t)*eta-2/d*epsilon*diff(u(x,t
),x)*diff(Gamma(x,t),t)*eta-2/d*epsilon*diff(u(x,t),x)^2*Gamma(x,t)^5*eta+4/d*epsilon*diff(u(x,t),x)^2*Gamma(x,t)^3*eta-8/d*epsilon*diff(Gamma(x,t),t
)^2*Gamma(x,t)^3*eta+8/d*epsilon*diff(Gamma(x,t),t)^2*Gamma(x,t)*eta-2/d*epsilon*diff(diff(u(x,t),t),x)*Gamma(x,t)^5*eta-2/d*epsilon*diff(diff(Gamma(
x,t),t),t)*Gamma(x,t)^4*eta+4/d*epsilon*diff(diff(u(x,t),t),x)*Gamma(x,t)^3*eta+4/d*epsilon*diff(diff(Gamma(x,t),t),t)*Gamma(x,t)^2*eta-2/d*epsilon*
diff(diff(Gamma(x,t),t),x)*u(x,t)*eta-2/d*epsilon*diff(diff(u(x,t),t),x)*Gamma(x,t)*eta-2*epsilon*diff(diff(Gamma(x,t),t),t)*u(x,t)^2*Gamma(x,t)^4*
eta-2*epsilon*diff(diff(u(x,t),t),t)*u(x,t)*Gamma(x,t)^5*eta+2*epsilon*diff(diff(Gamma(x,t),t),t)*u(x,t)^2*Gamma(x,t)^2*eta+2*epsilon*diff(diff(u(x,t
),t),t)*u(x,t)*Gamma(x,t)^3*eta-3*epsilon*diff(u(x,t),x)*diff(Gamma(x,t),t)*Gamma(x,t)^2*eta-4*epsilon*diff(u(x,t),x)*diff(Gamma(x,t),t)*Gamma(x,t)^2
*zeta-8*epsilon*diff(Gamma(x,t),x)^2*u(x,t)^4*Gamma(x,t)^3*eta-6*epsilon*diff(u(x,t),x)^2*u(x,t)^2*Gamma(x,t)^5*eta+8*epsilon*diff(Gamma(x,t),x)^2*u(
x,t)^2*Gamma(x,t)^3*eta-6*epsilon*diff(Gamma(x,t),x)^2*u(x,t)^2*Gamma(x,t)*eta-2*epsilon*diff(Gamma(x,t),x)^2*u(x,t)^2*Gamma(x,t)*zeta-8*epsilon*diff
(Gamma(x,t),t)^2*u(x,t)^2*Gamma(x,t)^3*eta+4*epsilon*diff(Gamma(x,t),t)^2*u(x,t)^2*Gamma(x,t)*eta-2*epsilon*diff(diff(Gamma(x,t),x),x)*u(x,t)^4*Gamma
(x,t)^4*eta-2*epsilon*diff(diff(u(x,t),x),x)*u(x,t)^3*Gamma(x,t)^5*eta-4*epsilon*diff(diff(Gamma(x,t),t),x)*u(x,t)^3*Gamma(x,t)^4*eta-4*epsilon*diff(
diff(u(x,t),t),x)*u(x,t)^2*Gamma(x,t)^5*eta+2*epsilon*diff(diff(Gamma(x,t),x),x)*u(x,t)^2*Gamma(x,t)^4*eta+epsilon*diff(diff(Gamma(x,t),t),x)*u(x,t)^
3*Gamma(x,t)^2*eta+4*epsilon*diff(diff(Gamma(x,t),t),x)*u(x,t)*Gamma(x,t)^4*eta+epsilon*diff(diff(u(x,t),t),x)*u(x,t)^2*Gamma(x,t)^3*eta-3*epsilon*
diff(diff(Gamma(x,t),x),x)*u(x,t)^2*Gamma(x,t)^2*eta-2*epsilon*diff(diff(u(x,t),x),x)*u(x,t)*Gamma(x,t)^3*eta-5*epsilon*diff(diff(Gamma(x,t),t),x)*u(
x,t)*Gamma(x,t)^2*eta = -1/ee*epsilon*diff(phi(x,t),x)*temp(x,t)*diff(chempot_on_temp(x,t),x)*u(x,t)^2*Gamma(x,t)^2*sigma_Q-1/ee*epsilon*diff(phi(x,t
),x)*sigma_Q*Gamma(x,t)^2*u(x,t)*temp(x,t)*diff(chempot_on_temp(x,t),t)+ee*diff(phi(x,t),x)*n(x,t)*Gamma(x,t)*u(x,t)+epsilon*diff(phi(x,t),x)^2*
sigma_Q*Gamma(x,t)-1/ee*epsilon*diff(phi(x,t),x)*sigma_Q*temp(x,t)*diff(chempot_on_temp(x,t),x), 2/d*epsilon*diff(Gamma(x,t),x)*diff(u(x,t),t)*u(x,t)
^3*Gamma(x,t)^4*eta+2/d*epsilon*diff(u(x,t),x)*diff(u(x,t),t)*u(x,t)^2*Gamma(x,t)^5*eta+2/d*epsilon*diff(Gamma(x,t),t)*diff(u(x,t),t)*u(x,t)^2*Gamma(
x,t)^4*eta-2/d*epsilon*u(x,t)*diff(u(x,t),x)*diff(Gamma(x,t),t)*Gamma(x,t)^4*eta+4/d*epsilon*u(x,t)*diff(u(x,t),x)*diff(Gamma(x,t),t)*Gamma(x,t)^2*
eta-2/d*epsilon*u(x,t)*diff(Gamma(x,t),x)*diff(u(x,t),t)*Gamma(x,t)^4*eta+4/d*epsilon*u(x,t)*diff(Gamma(x,t),x)*diff(u(x,t),t)*Gamma(x,t)^2*eta+2/d*
epsilon*diff(Gamma(x,t),x)*diff(u(x,t),x)*u(x,t)^4*Gamma(x,t)^4*eta+2/d*epsilon*diff(u(x,t),x)*diff(Gamma(x,t),t)*u(x,t)^3*Gamma(x,t)^4*eta-2/d*
epsilon*diff(Gamma(x,t),x)*diff(u(x,t),x)*u(x,t)^2*Gamma(x,t)^4*eta+4/d*epsilon*diff(Gamma(x,t),x)*diff(u(x,t),x)*u(x,t)^2*Gamma(x,t)^2*eta-2*epsilon
*diff(Gamma(x,t),x)*diff(u(x,t),x)*u(x,t)^4*Gamma(x,t)^4*eta-2*epsilon*diff(Gamma(x,t),x)*diff(u(x,t),t)*u(x,t)^3*Gamma(x,t)^4*eta+2*epsilon*u(x,t)*
diff(u(x,t),x)*diff(Gamma(x,t),t)*Gamma(x,t)^4*eta-7*epsilon*u(x,t)*diff(Gamma(x,t),x)*diff(u(x,t),t)*Gamma(x,t)^2*eta-7*epsilon*u(x,t)*diff(u(x,t),x
)*diff(Gamma(x,t),t)*Gamma(x,t)^2*eta-epsilon*u(x,t)*diff(u(x,t),x)*diff(Gamma(x,t),t)*Gamma(x,t)^2*zeta+2*epsilon*u(x,t)*diff(Gamma(x,t),x)*diff(u(x
,t),t)*Gamma(x,t)^4*eta-epsilon*u(x,t)*diff(Gamma(x,t),x)*diff(u(x,t),t)*Gamma(x,t)^2*zeta-2*epsilon*diff(u(x,t),x)*diff(Gamma(x,t),t)*u(x,t)^3*Gamma
(x,t)^4*eta-4*epsilon*diff(u(x,t),x)*diff(u(x,t),t)*u(x,t)^2*Gamma(x,t)^5*eta+2*epsilon*diff(Gamma(x,t),x)*diff(u(x,t),x)*u(x,t)^2*Gamma(x,t)^4*eta+2
/d*epsilon*u(x,t)*diff(diff(u(x,t),t),x)*Gamma(x,t)*eta+2/d*epsilon*diff(u(x,t),x)^2*u(x,t)^3*Gamma(x,t)^5*eta-2/d*epsilon*u(x,t)*diff(u(x,t),x)^2*
Gamma(x,t)^5*eta+4/d*epsilon*u(x,t)*diff(u(x,t),x)^2*Gamma(x,t)^3*eta-2/d*epsilon*Gamma(x,t)^5*diff(u(x,t),x)*diff(u(x,t),t)*eta-2/d*epsilon*Gamma(x,
t)^4*diff(Gamma(x,t),t)*diff(u(x,t),t)*eta+4/d*epsilon*Gamma(x,t)^3*diff(u(x,t),x)*diff(u(x,t),t)*eta+4/d*epsilon*Gamma(x,t)^2*diff(Gamma(x,t),t)*
diff(u(x,t),t)*eta+2/d*epsilon*u(x,t)*diff(Gamma(x,t),x)*diff(u(x,t),t)*eta+2/d*epsilon*u(x,t)*diff(u(x,t),x)*diff(Gamma(x,t),t)*eta-2*epsilon*diff(
Gamma(x,t),x)*diff(Gamma(x,t),t)*u(x,t)^4*Gamma(x,t)*eta-3*epsilon*diff(Gamma(x,t),x)*diff(u(x,t),t)*u(x,t)^3*Gamma(x,t)^2*eta-3*epsilon*diff(u(x,t),
x)*diff(Gamma(x,t),t)*u(x,t)^3*Gamma(x,t)^2*eta-2*epsilon*diff(u(x,t),x)*diff(u(x,t),t)*u(x,t)^2*Gamma(x,t)^3*eta-12*epsilon*diff(Gamma(x,t),x)*diff(
u(x,t),x)*u(x,t)^2*Gamma(x,t)^2*eta-epsilon*diff(Gamma(x,t),x)*diff(u(x,t),x)*u(x,t)^2*Gamma(x,t)^2*zeta-2*epsilon*diff(Gamma(x,t),t)*diff(u(x,t),t)*
u(x,t)^2*Gamma(x,t)^4*eta-4*epsilon*diff(Gamma(x,t),t)*diff(u(x,t),t)*u(x,t)^2*Gamma(x,t)^2*eta+Gamma(x,t)^2*diff(u(x,t),t)*P(x,t)+Gamma(x,t)^2*diff(
u(x,t),t)*e(x,t)-epsilon*diff(diff(Gamma(x,t),t),x)*zeta-epsilon*diff(diff(Gamma(x,t),t),x)*eta-epsilon*u(x,t)*diff(diff(Gamma(x,t),x),x)*eta-epsilon
*u(x,t)*diff(diff(Gamma(x,t),t),t)*eta-epsilon*u(x,t)*diff(diff(Gamma(x,t),t),t)*zeta+Gamma(x,t)^2*u(x,t)*diff(u(x,t),x)*e(x,t)+Gamma(x,t)^2*u(x,t)*
diff(u(x,t),x)*P(x,t)+2/d*epsilon*diff(diff(Gamma(x,t),t),x)*eta-epsilon*diff(diff(Gamma(x,t),t),x)*u(x,t)^2*zeta-4*epsilon*diff(Gamma(x,t),x)*diff(u
(x,t),x)*eta-2*epsilon*diff(Gamma(x,t),x)*diff(u(x,t),x)*zeta+2*epsilon*diff(Gamma(x,t),t)*diff(u(x,t),t)*eta-2*epsilon*diff(diff(u(x,t),x),x)*Gamma(
x,t)*eta-epsilon*diff(diff(Gamma(x,t),x),x)*u(x,t)*zeta-epsilon*diff(diff(u(x,t),x),x)*Gamma(x,t)*zeta-epsilon*diff(diff(u(x,t),t),t)*Gamma(x,t)^3*
eta+epsilon*diff(diff(Gamma(x,t),t),x)*Gamma(x,t)^2*eta+epsilon*diff(diff(u(x,t),t),t)*Gamma(x,t)*eta-epsilon*diff(diff(Gamma(x,t),t),x)*u(x,t)^2*eta
-epsilon*u(x,t)*diff(Gamma(x,t),x)*diff(u(x,t),t)*zeta-epsilon*u(x,t)*diff(u(x,t),x)*diff(Gamma(x,t),t)*zeta-4*epsilon*Gamma(x,t)^3*diff(u(x,t),x)*
diff(u(x,t),t)*eta+2*epsilon*Gamma(x,t)^2*diff(Gamma(x,t),x)*diff(u(x,t),x)*eta-2*epsilon*diff(Gamma(x,t),x)^2*u(x,t)^3*Gamma(x,t)*eta-6*epsilon*u(x,
t)*diff(u(x,t),x)^2*Gamma(x,t)^3*eta+2*epsilon*u(x,t)*diff(Gamma(x,t),x)^2*Gamma(x,t)*eta-epsilon*u(x,t)*diff(u(x,t),x)^2*Gamma(x,t)^3*zeta-2*epsilon
*u(x,t)*diff(u(x,t),t)^2*Gamma(x,t)^5*eta-2*epsilon*diff(Gamma(x,t),t)^2*u(x,t)^3*Gamma(x,t)*eta+2*epsilon*u(x,t)*diff(Gamma(x,t),t)^2*Gamma(x,t)*eta
-2*epsilon*diff(u(x,t),x)^2*u(x,t)^3*Gamma(x,t)^5*eta-epsilon*diff(diff(Gamma(x,t),t),x)*u(x,t)^4*Gamma(x,t)^2*eta-epsilon*diff(diff(u(x,t),t),x)*u(x
,t)^3*Gamma(x,t)^3*eta-epsilon*diff(diff(Gamma(x,t),x),x)*u(x,t)^3*Gamma(x,t)^2*eta-2*epsilon*diff(diff(u(x,t),x),x)*u(x,t)^2*Gamma(x,t)^3*eta-
epsilon*diff(diff(Gamma(x,t),t),t)*u(x,t)^3*Gamma(x,t)^2*eta-3*epsilon*u(x,t)*diff(diff(u(x,t),t),x)*Gamma(x,t)^3*eta+epsilon*u(x,t)*diff(diff(Gamma(
x,t),x),x)*Gamma(x,t)^2*eta-epsilon*u(x,t)*diff(diff(u(x,t),t),x)*Gamma(x,t)*eta-epsilon*diff(diff(u(x,t),t),t)*u(x,t)^2*Gamma(x,t)^3*eta-epsilon*u(x
,t)*diff(diff(u(x,t),t),x)*Gamma(x,t)*zeta+epsilon*u(x,t)*diff(diff(Gamma(x,t),t),t)*Gamma(x,t)^2*eta+2/d*epsilon*u(x,t)*diff(diff(Gamma(x,t),t),t)*
eta+2/d*epsilon*diff(diff(Gamma(x,t),t),x)*u(x,t)^2*eta+2/d*epsilon*diff(diff(Gamma(x,t),x),x)*u(x,t)*eta+2/d*epsilon*diff(diff(u(x,t),x),x)*Gamma(x,
t)*eta+4/d*epsilon*diff(Gamma(x,t),x)*diff(u(x,t),x)*eta+2*epsilon*Gamma(x,t)^4*diff(Gamma(x,t),t)*diff(u(x,t),t)*eta-6*epsilon*Gamma(x,t)^2*diff(
Gamma(x,t),t)*diff(u(x,t),t)*eta+2*epsilon*Gamma(x,t)*diff(Gamma(x,t),x)*diff(Gamma(x,t),t)*eta-epsilon*Gamma(x,t)^3*diff(u(x,t),x)*diff(u(x,t),t)*
zeta-epsilon*Gamma(x,t)^2*diff(Gamma(x,t),t)*diff(u(x,t),t)*zeta-epsilon*u(x,t)*diff(Gamma(x,t),x)*diff(u(x,t),t)*eta-epsilon*u(x,t)*diff(u(x,t),x)*
diff(Gamma(x,t),t)*eta+u(x,t)*diff(P(x,t),t)+diff(P(x,t),x) = -1/ee*epsilon*diff(phi(x,t),x)*sigma_Q*Gamma(x,t)^2*u(x,t)*temp(x,t)*diff(
chempot_on_temp(x,t),x)-1/ee*epsilon*diff(phi(x,t),x)*temp(x,t)*diff(chempot_on_temp(x,t),t)*Gamma(x,t)^2*sigma_Q+ee*diff(phi(x,t),x)*n(x,t)*Gamma(x,
t)+1/ee*epsilon*diff(phi(x,t),x)*sigma_Q*temp(x,t)*diff(chempot_on_temp(x,t),t)+1/ee*epsilon*diff(phi(x,t),x)*temp(x,t)*diff(chempot_on_temp(x,t),x)*
u(x,t)^3*Gamma(x,t)^2*sigma_Q+1/ee*epsilon*diff(phi(x,t),x)*sigma_Q*Gamma(x,t)^2*u(x,t)^2*temp(x,t)*diff(chempot_on_temp(x,t),t)-ee*diff(phi(x,t),x)*
n(x,t)*Gamma(x,t)*u(x,t)^2+1/ee*epsilon*u(x,t)*diff(phi(x,t),x)*sigma_Q*temp(x,t)*diff(chempot_on_temp(x,t),x), epsilon*diff(s(x,t),x) = -8/temp(x,t)
/d*diff(Gamma(x,t),x)*u(x,t)^3*eta*diff(Gamma(x,t),t)*Gamma(x,t)^2+6/temp(x,t)/d*diff(Gamma(x,t),x)*u(x,t)^3*eta*Gamma(x,t)^5*diff(u(x,t),x)+8/temp(x
,t)/d*diff(Gamma(x,t),x)*u(x,t)^3*eta*Gamma(x,t)^4*diff(Gamma(x,t),t)-4/temp(x,t)/d*diff(Gamma(x,t),x)*u(x,t)^5*eta*Gamma(x,t)^5*diff(u(x,t),x)-8/
temp(x,t)/d*diff(Gamma(x,t),x)*u(x,t)^3*eta*Gamma(x,t)^3*diff(u(x,t),x)-4/temp(x,t)/d*diff(Gamma(x,t),x)*u(x,t)*eta*Gamma(x,t)*diff(u(x,t),x)-4/temp(
x,t)/d*diff(Gamma(x,t),x)*u(x,t)^2*eta*Gamma(x,t)^3*diff(u(x,t),t)-2/temp(x,t)/d*Gamma(x,t)^6*diff(u(x,t),x)*eta*u(x,t)^3*diff(u(x,t),t)-4/temp(x,t)/
d*Gamma(x,t)^4*diff(u(x,t),x)*eta*u(x,t)*diff(u(x,t),t)+4/temp(x,t)*diff(Gamma(x,t),x)/d*eta*Gamma(x,t)^3*u(x,t)*diff(u(x,t),x)-2/temp(x,t)*diff(
Gamma(x,t),x)/d*eta*Gamma(x,t)^5*u(x,t)*diff(u(x,t),x)+2*temp(x,t)/ee^2*diff(chempot_on_temp(x,t),x)*sigma_Q*Gamma(x,t)^2*u(x,t)*diff(chempot_on_temp
(x,t),t)+2/temp(x,t)/d*Gamma(x,t)^6*diff(u(x,t),t)*eta*u(x,t)*diff(u(x,t),x)+2/temp(x,t)/d*Gamma(x,t)^5*diff(u(x,t),t)*eta*u(x,t)*diff(Gamma(x,t),t)-\
2/temp(x,t)/d*Gamma(x,t)^5*diff(u(x,t),t)*eta*u(x,t)^3*diff(Gamma(x,t),t)-4/temp(x,t)/d*Gamma(x,t)^3*diff(u(x,t),t)*eta*diff(Gamma(x,t),t)*u(x,t)+2/
temp(x,t)/d*diff(Gamma(x,t),x)*eta*Gamma(x,t)^5*u(x,t)^2*diff(u(x,t),t)-2/temp(x,t)/d*diff(Gamma(x,t),x)*u(x,t)^4*eta*Gamma(x,t)^5*diff(u(x,t),t)-4/
temp(x,t)*diff(Gamma(x,t),x)/d*eta*Gamma(x,t)^4*u(x,t)*diff(Gamma(x,t),t)+8/temp(x,t)*diff(Gamma(x,t),x)/d*eta*Gamma(x,t)^2*diff(Gamma(x,t),t)*u(x,t)
-4/temp(x,t)/d*Gamma(x,t)^5*diff(u(x,t),x)*eta*diff(Gamma(x,t),t)*u(x,t)^4-8/temp(x,t)/d*Gamma(x,t)^3*diff(u(x,t),x)*eta*diff(Gamma(x,t),t)*u(x,t)^2+
6/temp(x,t)/d*Gamma(x,t)^5*diff(u(x,t),x)*eta*u(x,t)^2*diff(Gamma(x,t),t)-4/temp(x,t)/d*diff(Gamma(x,t),x)*u(x,t)^5*eta*diff(Gamma(x,t),t)*Gamma(x,t)
^4-4/temp(x,t)/d*Gamma(x,t)*diff(u(x,t),x)*eta*diff(Gamma(x,t),t)+4/temp(x,t)*diff(Gamma(x,t),x)*u(x,t)^5*eta*diff(Gamma(x,t),t)*Gamma(x,t)^4+6/temp(
x,t)*diff(Gamma(x,t),x)*u(x,t)^3*eta*diff(Gamma(x,t),t)*Gamma(x,t)^2-4/temp(x,t)*diff(Gamma(x,t),x)*u(x,t)^3*eta*Gamma(x,t)^5*diff(u(x,t),x)-8/temp(x
,t)*diff(Gamma(x,t),x)*u(x,t)^3*eta*Gamma(x,t)^4*diff(Gamma(x,t),t)+4/temp(x,t)*diff(Gamma(x,t),x)*u(x,t)^5*eta*Gamma(x,t)^5*diff(u(x,t),x)+8/temp(x,
t)*diff(Gamma(x,t),x)*u(x,t)^3*eta*Gamma(x,t)^3*diff(u(x,t),x)+4/temp(x,t)*diff(Gamma(x,t),x)*u(x,t)*eta*Gamma(x,t)*diff(u(x,t),x)-4/temp(x,t)*diff(
Gamma(x,t),x)*eta*Gamma(x,t)^5*u(x,t)^2*diff(u(x,t),t)-6/temp(x,t)*diff(Gamma(x,t),x)*eta*Gamma(x,t)^2*diff(Gamma(x,t),t)*u(x,t)+4/temp(x,t)*diff(
Gamma(x,t),x)*eta*Gamma(x,t)^4*diff(Gamma(x,t),t)*u(x,t)-1/temp(x,t)*diff(Gamma(x,t),x)*zeta*Gamma(x,t)^3*u(x,t)*diff(u(x,t),x)-2/temp(x,t)*diff(
Gamma(x,t),x)*zeta*Gamma(x,t)^2*u(x,t)*diff(Gamma(x,t),t)+4/temp(x,t)*diff(Gamma(x,t),x)*u(x,t)^4*eta*Gamma(x,t)^5*diff(u(x,t),t)+6/temp(x,t)*diff(
Gamma(x,t),x)*u(x,t)^2*eta*Gamma(x,t)^3*diff(u(x,t),t)+2/temp(x,t)*diff(Gamma(x,t),x)*u(x,t)^3*zeta*Gamma(x,t)^3*diff(u(x,t),x)+2/temp(x,t)*diff(
Gamma(x,t),x)*u(x,t)^3*zeta*diff(Gamma(x,t),t)*Gamma(x,t)^2+2/temp(x,t)*diff(Gamma(x,t),x)*u(x,t)*zeta*Gamma(x,t)*diff(u(x,t),x)-4/temp(x,t)*Gamma(x,
t)^3*diff(u(x,t),x)*eta*u(x,t)*diff(Gamma(x,t),x)+4/temp(x,t)*Gamma(x,t)^6*diff(u(x,t),x)*eta*u(x,t)^3*diff(u(x,t),t)+1/temp(x,t)*Gamma(x,t)^4*diff(u
(x,t),t)*zeta*u(x,t)*diff(u(x,t),x)+1/temp(x,t)*Gamma(x,t)^3*diff(u(x,t),t)*zeta*u(x,t)*diff(Gamma(x,t),t)-2/temp(x,t)*diff(Gamma(x,t),t)*u(x,t)^3*
eta*Gamma(x,t)^3*diff(u(x,t),t)-2/temp(x,t)*diff(Gamma(x,t),t)*u(x,t)*eta*Gamma(x,t)*diff(u(x,t),t)+1/temp(x,t)*Gamma(x,t)^3*diff(u(x,t),t)*zeta*u(x,
t)^2*diff(Gamma(x,t),x)+4/temp(x,t)/d*diff(Gamma(x,t),t)^2*u(x,t)^2*eta*Gamma(x,t)^4-2/temp(x,t)/d*diff(Gamma(x,t),t)^2*u(x,t)^4*eta*Gamma(x,t)^4-4/
temp(x,t)/d*diff(Gamma(x,t),t)^2*u(x,t)^2*eta*Gamma(x,t)^2-2/temp(x,t)*diff(Gamma(x,t),t)/d*eta*Gamma(x,t)^5*diff(u(x,t),x)+4/temp(x,t)*diff(Gamma(x,
t),t)/d*eta*Gamma(x,t)^3*diff(u(x,t),x)-4/temp(x,t)*Gamma(x,t)^5*diff(u(x,t),t)*eta*u(x,t)*diff(Gamma(x,t),t)+4/temp(x,t)*Gamma(x,t)^5*diff(u(x,t),t)
*eta*u(x,t)^3*diff(Gamma(x,t),t)+6/temp(x,t)*Gamma(x,t)^3*diff(u(x,t),t)*eta*diff(Gamma(x,t),t)*u(x,t)+4/temp(x,t)*diff(Gamma(x,t),x)^2/d*eta*Gamma(x
,t)^2*u(x,t)^2-2/temp(x,t)*diff(Gamma(x,t),x)^2/d*eta*Gamma(x,t)^4*u(x,t)^2-2/ee*diff(chempot_on_temp(x,t),t)*sigma_Q*diff(phi(x,t),x)*Gamma(x,t)*u(x
,t)+temp(x,t)/ee^2*diff(chempot_on_temp(x,t),x)^2*u(x,t)^2*Gamma(x,t)^2*sigma_Q+4/temp(x,t)*Gamma(x,t)^4*diff(u(x,t),x)*eta*u(x,t)*diff(u(x,t),t)+2/
temp(x,t)*Gamma(x,t)^3*diff(u(x,t),x)*zeta*diff(Gamma(x,t),t)*u(x,t)^2+4/temp(x,t)*Gamma(x,t)^5*diff(u(x,t),x)*eta*diff(Gamma(x,t),t)*u(x,t)^4+4/temp
(x,t)*Gamma(x,t)^3*diff(u(x,t),x)*eta*diff(Gamma(x,t),t)*u(x,t)^2-4/temp(x,t)*Gamma(x,t)^5*diff(u(x,t),x)*eta*u(x,t)^2*diff(Gamma(x,t),t)+4/temp(x,t)
/d*diff(Gamma(x,t),x)^2*u(x,t)^4*eta*Gamma(x,t)^4-2/temp(x,t)/d*diff(Gamma(x,t),x)^2*u(x,t)^6*eta*Gamma(x,t)^4-4/temp(x,t)/d*diff(Gamma(x,t),x)^2*u(x
,t)^4*eta*Gamma(x,t)^2-4/temp(x,t)/d*diff(Gamma(x,t),x)*u(x,t)*eta*diff(Gamma(x,t),t)+2/temp(x,t)/d*Gamma(x,t)^6*diff(u(x,t),x)^2*eta*u(x,t)^2-2/temp
(x,t)/d*Gamma(x,t)^6*diff(u(x,t),x)^2*eta*u(x,t)^4-4/temp(x,t)/d*Gamma(x,t)^4*diff(u(x,t),x)^2*eta*u(x,t)^2+1/temp(x,t)*diff(Gamma(x,t),t)^2*zeta+2/
temp(x,t)*diff(Gamma(x,t),t)^2*eta-1/temp(x,t)*diff(Gamma(x,t),x)^2*eta-temp(x,t)/ee^2*diff(chempot_on_temp(x,t),t)^2*sigma_Q+1/temp(x,t)*diff(phi(x,
t),x)^2*Gamma(x,t)^2*sigma_Q+2/temp(x,t)*diff(Gamma(x,t),t)^2*eta*Gamma(x,t)^4-4/temp(x,t)*diff(Gamma(x,t),t)^2*eta*Gamma(x,t)^2-1/temp(x,t)*diff(
Gamma(x,t),t)^2*zeta*Gamma(x,t)^2-1/temp(x,t)*diff(Gamma(x,t),t)^2*u(x,t)^2*eta+1/temp(x,t)*Gamma(x,t)^4*diff(u(x,t),t)^2*eta-1/temp(x,t)*Gamma(x,t)^
2*diff(u(x,t),t)^2*eta+1/temp(x,t)*diff(Gamma(x,t),x)^2*eta*Gamma(x,t)^2+1/temp(x,t)*diff(Gamma(x,t),x)^2*u(x,t)^2*zeta+1/temp(x,t)*Gamma(x,t)^2*diff
(u(x,t),x)^2*zeta-2/temp(x,t)*diff(Gamma(x,t),t)^2/d*eta+2/temp(x,t)*diff(Gamma(x,t),x)^2*u(x,t)^2*eta+2/temp(x,t)*Gamma(x,t)^2*diff(u(x,t),x)^2*eta+
temp(x,t)/ee^2*diff(chempot_on_temp(x,t),x)^2*sigma_Q+2/temp(x,t)*diff(Gamma(x,t),x)^2*eta*Gamma(x,t)^4*u(x,t)^2-1/temp(x,t)*diff(Gamma(x,t),x)^2*
zeta*Gamma(x,t)^2*u(x,t)^2-2/temp(x,t)*diff(Gamma(x,t),x)*eta*Gamma(x,t)^3*diff(u(x,t),t)+2/temp(x,t)*diff(Gamma(x,t),x)*eta*Gamma(x,t)*diff(u(x,t),t
)+1/temp(x,t)*Gamma(x,t)^4*diff(u(x,t),x)^2*zeta*u(x,t)^2+2/temp(x,t)*Gamma(x,t)*diff(u(x,t),x)*zeta*diff(Gamma(x,t),t)-5/temp(x,t)*diff(Gamma(x,t),x
)^2*u(x,t)^2*eta*Gamma(x,t)^2+1/temp(x,t)*diff(Gamma(x,t),x)^2*u(x,t)^4*zeta*Gamma(x,t)^2+2/temp(x,t)*diff(Gamma(x,t),x)*u(x,t)*zeta*diff(Gamma(x,t),
t)-2/temp(x,t)*diff(Gamma(x,t),t)^2/d*eta*Gamma(x,t)^4+4/temp(x,t)*diff(Gamma(x,t),t)^2/d*eta*Gamma(x,t)^2-4/temp(x,t)*diff(Gamma(x,t),t)^2*u(x,t)^2*
eta*Gamma(x,t)^4+2/temp(x,t)*diff(Gamma(x,t),t)^2*u(x,t)^4*eta*Gamma(x,t)^4+5/temp(x,t)*diff(Gamma(x,t),t)^2*u(x,t)^2*eta*Gamma(x,t)^2-4/temp(x,t)*
diff(Gamma(x,t),x)^2*u(x,t)^4*eta*Gamma(x,t)^4+2/temp(x,t)*diff(Gamma(x,t),x)^2*u(x,t)^6*eta*Gamma(x,t)^4+4/temp(x,t)*diff(Gamma(x,t),x)^2*u(x,t)^4*
eta*Gamma(x,t)^2+2/temp(x,t)*diff(Gamma(x,t),x)*u(x,t)*eta*diff(Gamma(x,t),t)+2/temp(x,t)*Gamma(x,t)^6*diff(u(x,t),x)^2*eta*u(x,t)^4+4/temp(x,t)*
Gamma(x,t)^4*diff(u(x,t),x)^2*eta*u(x,t)^2-2/temp(x,t)/d*diff(Gamma(x,t),x)^2*u(x,t)^2*eta-2/temp(x,t)/d*Gamma(x,t)^2*diff(u(x,t),x)^2*eta+1/temp(x,t
)*diff(Gamma(x,t),t)^2*u(x,t)^2*zeta*Gamma(x,t)^2+temp(x,t)/ee^2*diff(chempot_on_temp(x,t),t)^2*Gamma(x,t)^2*sigma_Q-1/temp(x,t)*diff(phi(x,t),x)^2*
Gamma(x,t)^2*u(x,t)^2*sigma_Q-2/ee*diff(chempot_on_temp(x,t),x)*sigma_Q*diff(phi(x,t),x)*Gamma(x,t)+2/temp(x,t)*Gamma(x,t)^6*diff(u(x,t),t)^2*eta*u(x
,t)^2-1/temp(x,t)*Gamma(x,t)^4*diff(u(x,t),t)^2*eta*u(x,t)^2-1/temp(x,t)*diff(Gamma(x,t),t)*zeta*Gamma(x,t)^3*diff(u(x,t),x)-1/temp(x,t)*diff(Gamma(x
,t),t)^2*u(x,t)^4*eta*Gamma(x,t)^2]:

cleaner_PDES := [
diff(n(x,t)*Gamma(x,t),t)+diff(n(x,t)*u(x,t)*Gamma(x,t),x) = 0,
diff(Gamma(x,t)^2*(e(x,t)+P(x,t)),t)+diff(Gamma(x,t)^2*u(x,t)*(e(x,t)+P(x,t)),x)-diff(P(x,t),t)=Gamma(x,t)*(-ee*n(x,t))*u(x,t)*E(x,t),
Gamma(x,t)^2*(e(x,t)+P(x,t))*(diff(u(x,t),t)+u(x,t)*diff(u(x,t),x))+(u(x,t)*diff(P(x,t),t)+diff(P(x,t),x))=Gamma(x,t)*(-ee*n(x,t))*(E(x,t)-u(x,t)^2*E(x,t))]:

cleaner_PDES := eval(%,
{E=((x,t)->-diff(phi(x,t),x))}):

# Remove dissipation
eval(PDEs[1..3], {sigma_Q = 0, eta=0, zeta=0}):

expand(% - cleaner_PDES):

CodeTools:-Test(%, [0,0,0], label="Verify form of PDEs", quiet=true):

# Insert definition of Gamma
Gamma = unapply(1/sqrt(1-u(x,t)^2),x,t):
PDEs := eval(PDEs,%):

# Insert electric potential
phi = unapply(AA/(-ee)*(n(x,t) + 1/3*epsilon*d1*d2*diff(n(x,t),x,x)),x,t):
PDEs := eval(PDEs,%):

# Insert definition of chempot_on_temp
chempot_on_temp = unapply(chempot(x,t)/temp(x,t),x,t):
PDEs := eval(PDEs, %):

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

# Fermi-regime?
fermi := true:

if fermi then
  Fermi := 1:
else
  Fermi := 0:
end if:

# Remove extra factors of Gamma
pdes := map(x -> [x[1]/Gamma,x[2],x[3]*Gamma,x[4]], pdes):
pdes := eval(pdes, Gamma = 1/sqrt(1-u__0(x,t__0,t__1)^2)):

# Equilibrium Solution
pdes := eval(pdes, {
  n__0 = ((x,t0,t1) -> n0),
  P__0 = ((x,t0,t1) -> P0),
  e__0 = ((x,t0,t1) -> e0),
  u__0 = ((x,t0,t1) -> u0),
  chempot__0 = ((x,t0,t1) -> mu0),
  temp__0 = ((x,t0,t1) -> T0),
  s__0 = ((x,t0,t1) -> s0)
}):

# Separate entropy divergence from pdes
entropy_div := [pdes[1,4],pdes[2,4]]:
pdes := [pdes[1,1..3],pdes[2,1..3]]:

## Check entropy divergence
{Gamma = 1/sqrt(1-u0^2),
#v0 = -u0*(d-1)/(d-u0^2) +AA*n0^2*u0/(2*Gamma*P0*(d+1)*(1-u0^2/d)) + 1/(1-u0^2/d)/Gamma^2/sqrt(d)*sqrt(1+AA*d*Gamma*n0^2/P0/(d+1) + AA^2*d*Gamma^2*n0^4*u0^2/4/P0^2/(d+1)^2),
n__1 = ((x,t__0,t__1) -> n1(x+v0*t__0,t__1)+_F3(t__1)),
P__1 = ((x,t__0,t__1) -> (P0*(1+d)/n0*(u0+v0)^2/(1+u0*v0)^2 - AA*n0/Gamma/(1+u0*v0))*n1(x+v0*t__0,t__1)+_F2(t__1)),
u__1 = ((x,t__0,t__1) -> -1/n0/Gamma^2*(v0+u0)/(1+u0*v0)*n1(x+v0*t__0,t__1)+_F1(t__1))}:

{B=1}:
eval['recurse'](entropy_div[2],%):
eval(%, Gamma = 1/sqrt(1-u0^2)):
eval(%,u0=0):

# Known form of entropy divergence for u0=0
D[1](s__1)(x,t__0,t__1) = 1/T0*AA^2/ee^2*D[1](n__1)(x,t__0,t__1)^2*sigma_Q+2/ee^2*(D[1](chempot__1)(x,t__0,t__1)/T0-mu0/T0^2*D[1](temp__1)(x,t__0,
t__1))*sigma_Q*AA*D[1](n__1)(x,t__0,t__1)-2/T0/d*D[1](u__1)(x,t__0,t__1)^2*eta+2/T0*D[1](u__1)(x,t__0,t__1)^2*eta+T0/ee^2*(D[1](chempot__1)(x,t__0,
t__1)/T0-mu0/T0^2*D[1](temp__1)(x,t__0,t__1))^2*sigma_Q+1/T0*D[1](u__1)(x,t__0,t__1)^2*zeta:

verify(%,%%,simplify):
CodeTools:-Test(%, true, label="Check Entropy Divergence", quiet=true):

## Check cleaner form of first-order solutions

# Define thermodynamic expansion of pressure P in terms of mu and T
# P = abs(mu_0)^(d+1)*(C__0+eps*C__1*(T/mu)^2+eps^2*C__2*(T/mu)^4)
C__0 := 8*surfNsphere__dMinus1/(2*Pi*hbar*v__F)*(1/(2*(d+1)*d)):
C__1 := 8*surfNsphere__dMinus1/(2*Pi*hbar*v__F)*(Pi^2/12):
C__2 := 8*surfNsphere__dMinus1/(2*Pi*hbar*v__F)*(7*Pi^4/720):

# Move to lhs
# Thermodynamic Relations
eval['recurse'](pdes, {
  e0 = P0*d,
  e__1 =       ((x,t0,t1) -> P__1(x,t0,t1)*d),
  chempot__1 = ((x,t0,t1) -> mu0*(n__1(x,t0,t1)/n0-P__1(x,t0,t1)/P0*(d-1)/(d+1))),
  temp__1 =    ((x,t0,t1) -> T0*(chempot__1(x,t0,t1)/mu0-1/2*C__0/C__1*(mu0/T0)^2*(n__2(x,t0,t1)/n0*(d+1)-P__2(x,t0,t1)/P0*d+chempot__1(x,t0,t1)^2/mu0^2*d*(d+1)/2+2*C__1/C__0*d*(T0/mu0)^2*(chempot__1(x,t0,t1)/mu0)+3*C__2/C__0*(T0/mu0)^4))),
  e__2 =       ((x,t0,t1) -> P__2(x,t0,t1)*d)
}):
pdes := map2(map,x -> lhs(x) - rhs(x) = 0, %):

{Gamma = 1/sqrt(1-u0^2),
v0 = -u0*(d-1)/(d-u0^2) +AA*n0^2*u0/(2*Gamma*P0*(d+1)*(1-u0^2/d)) + 1/(1-u0^2/d)/Gamma^2/sqrt(d)*sqrt(1+AA*d*Gamma*n0^2/P0/(d+1) + AA^2*d*Gamma^2*n0^4*u0^2/4/P0^2/(d+1)^2),
n__1 = ((x,t__0,t__1) -> n1(x+v0*t__0,t__1)+_F3(t__1)),
P__1 = ((x,t__0,t__1) -> (P0*(1+d)/n0*(u0+v0)^2/(1+u0*v0)^2 - AA*n0/Gamma/(1+u0*v0))*n1(x+v0*t__0,t__1)+_F2(t__1)),
u__1 = ((x,t__0,t__1) -> -1/n0/Gamma^2*(v0+u0)/(1+u0*v0)*n1(x+v0*t__0,t__1)+_F1(t__1))}:

eval['recurse'](pdes[1],%):
eval(%, Gamma = 1/sqrt(1-u0^2)):
expand(%):
simplify(%):

CodeTools:-Test(%,[0=0,0=0,0=0],label="Check cleaner form of first-order solutions", quiet=true):

## Verify cleaner form is equivalent (assuming n__2,u__2,P__2 right moving waves at speed v0)

# Only consider third-order equation
pdes[2]:

# Combine equations assuming travelling waves
DiracEq:=
Gamma*AA*n0*d*%[1]+%[2]*(1+u0*v0)
  -Gamma*%[3]*(v0*(u0^2+d) + u0*(d+1)):

pdes[2]:
FermiTerms:=-Gamma*%[2]*(1+u0*v0)+Gamma^2*%[3]*(v0*(u0^2+d)+u0*(d+1))
  +AA*d*n0^2/P0/(d+1)*(Gamma*u0*%[3]-%[2]):

(u0+v0)*DiracEq+Fermi/2*C__0/C__1*sigma_Q/ee^2*mu0^3/T0^2*(d+1)/n0*(1+u0*v0)^2*diff(FermiTerms,x):

# Travelling wave solutions
eval(%, {
  n__2 = ((x,t0,t1) -> n2(x+v0*t0,t1)),
  u__2 = ((x,t0,t1) -> u2(x+v0*t0,t1)),
  P__2 = ((x,t0,t1) -> P2(x+v0*t0,t1))
}):

# Insert first-order solutions
eval['recurse'](%, {
  v0 = -u0*(d-1)/(d-u0^2) +AA*n0^2*u0/(2*Gamma*P0*(d+1)*(1-u0^2/d)) + 1/(1-u0^2/d)/Gamma^2/sqrt(d)*sqrt(1+AA*d*Gamma*n0^2/P0/(d+1) + AA^2*d*Gamma^2*n0^4*u0^2/4/P0^2/(d+1)^2),
  n__1 = ((x,t__0,t__1) -> n1(x+v0*t__0,t__1)),
  P__1 = ((x,t__0,t__1) -> (P0*(1+d)/n0*(u0+v0)^2/(1+u0*v0)^2 - AA*n0/Gamma/(1+u0*v0))*n__1(x,t__0,t__1)+Fermi*P0*(C__1/C__0/d*(T0/mu0)^2)),
  u__1 = ((x,t__0,t__1) -> -1/n0/Gamma^2*(v0+u0)/(1+u0*v0)*n1(x+v0*t__0,t__1)+U1)}
):

# Replace argument with left-moving coordinate
result_assume := subs((-u0*(d-1)/(-u0^2+d)+1/2*AA*n0^2*u0/Gamma/P0/ (d+1)/(1-u0^2/d)+1/2/(1-u0^2/d)/Gamma^2/d^(1/2)*(4+4*AA*d*Gamma*n0^2/P0/(d+1)+
AA^2*d*Gamma^2*n0^4*u0^2/P0^2/(d+1)^2)^(1/2))*t__0+x=X,%):

## Cleaner form of KdV
coefficients:=
{
A = (u0+v0)*Gamma^2*(d+1)*P0/n0/(1+u0*v0)^2*(d*(u0+v0)*(2-u0*(u0-v0))-u0*(1+u0*v0)^2),
B = (u0+v0)*Gamma/(1+u0*v0)^3/n0^2*(-AA*(1+u0*v0)*n0^2*(d^2*(u0+v0)^2+d*(u0*v0*(1-3*u0^2)+(1+v0^2)*(1-2*u0^2))-(1+u0*v0)^2)+Gamma*(u0+v0)*(d+1)*P0*(3*u0*(1+u0*v0)^3+d^2*(u0+v0)^3-d*(u0+v0)*(3*(1+u0*v0)^2+(u0+v0)*(u0*(1+3*u0*v0)-2*v0)))),
C = -1/3*AA*d*d1*d2*Gamma*n0*(u0+v0),
F = Gamma^3*(v0+u0)*((u0*v0+1)*((d+1)*(u0+v0)-3*u0*(1+u0*v0))*d*n0^2*AA-P0*(d+1)*Gamma*(d^2*(v0+u0)^3-(v0+u0)*((6*u0^2-2)*v0^2+(3*u0^3+5*u0)*v0+u0^2+3)*d+3*u0*(u0*v0+1)^3))*U1/(u0*v0+1)^2/n0-Fermi*((d+1)/n0*Gamma^2*(u0+v0)/(1+u0*v0)*((1+u0*v0)*(2*u0*v0+1+u0^2)-(u0+v0)*(v0*(u0^2+d)+u0*(1+d)))*C__1/C__0*(T0/mu0)^2*P0/d),
G = -d*Gamma*(1+u0*v0)/n0*(AA^2*n0^2*sigma_Q/ee^2+Gamma^2*(u0+v0)^2*(zeta+2*eta*(1-1/d)))
}:

# Define KdV-Burgers eq
KdVB := -(A*D[2](n1)(X,t__1)+F*D[1](n1)(X,t__1)+B*n1(X,t__1)*D[1](n1)(X,t__1) +C*D[1,1,1](n1)(X,t__1) + G*D[1,1](n1)(X,t__1)):
# Don't add higher order terms to KdVB to get full (n1,u1,etc as well as n2,u2,etc
# terms), cleaner compat equations: these terms drop out automatically
# since we assumed u2,n2,etc were right moving waves at the correct
# phase speed
0=(u0+v0)*KdVB-(1+u0*v0)^2*Fermi/2*Gamma*C__0/C__1*sigma_Q/ee^2*mu0^3/T0^2*(d+1)/n0*diff(KdVB,X)
  +(1+u0*v0)^3*Fermi/2*Gamma^2*C__0/C__1*sigma_Q/ee^2*mu0^3/T0^2*(d+1)/n0*diff(n1(X,t__1),X$3)*AA^2*d*n0*sigma_Q/ee^2:

convert(%,D):
eval['recurse'](%, coefficients):

compat_assume := %:

# Compare to cleaner equations
result_assume - compat_assume:
lhs(%)-rhs(%)=0:

eval(%, v0 = -u0*(d-1)/(d-u0^2) +AA*n0^2*u0/(2*Gamma*P0*(d+1)*(1-u0^2/d)) + 1/(1-u0^2/d)/Gamma^2/sqrt(d)*sqrt(1+AA*d*Gamma*n0^2/P0/(d+1) + AA^2*d*Gamma^2*n0^4*u0^2/4/P0^2/(d+1)^2)):
eval(%, Gamma = 1/sqrt(1-u0^2)):

radnormal(%):
expand(%):
CodeTools:-Test(%, 0=0, label="Check cleaner form of KdV (assuming right-moving)", quiet=true):

# Verify cleaner form is equivalent (w/o assuming n__2,u__2,P__2 right moving waves at speed v0)

# Only consider third-order equation
pdes[2]:

# Combine equations assuming travelling waves
DiracEq:=
Gamma*AA*n0*d*diff(%[1],x) +diff(%[2],x)+u0*diff(%[2],t__0)
  -Gamma*((u0^2+d)*diff(%[3],t__0) + u0*(d+1)*diff(%[3],x)):

pdes[2]:
FermiTerms:=-Gamma*(diff(%[2],x)+u0*diff(%[2],t__0))+Gamma^2*((u0^2+d)*diff(%[3],t__0)+u0*(d+1)*diff(%[3],x))
  +AA*d*n0^2/P0/(d+1)*diff(Gamma*u0*%[3]-%[2],x):

diff(DiracEq,t__0) + u0*diff(DiracEq,x)
  +Fermi/2*C__0/C__1*sigma_Q/ee^2*mu0^3/T0^2*(d+1)/n0*(diff(FermiTerms,x$2)
  +2*u0*diff(FermiTerms,x,t__0)+u0^2*diff(FermiTerms,t__0$2)):

# Insert first-order solutions
eval['recurse'](%, {
  v0 = -u0*(d-1)/(d-u0^2) +AA*n0^2*u0/(2*Gamma*P0*(d+1)*(1-u0^2/d)) + 1/(1-u0^2/d)/Gamma^2/sqrt(d)*sqrt(1+AA*d*Gamma*n0^2/P0/(d+1) + AA^2*d*Gamma^2*n0^4*u0^2/4/P0^2/(d+1)^2),
  n__1 = ((x,t__0,t__1) -> n1(x+v0*t__0,t__1)),
  P__1 = ((x,t__0,t__1) -> (P0*(1+d)/n0*(u0+v0)^2/(1+u0*v0)^2 - AA*n0/Gamma/(1+u0*v0))*n__1(x,t__0,t__1)+Fermi*P0*(C__1/C__0/d*(T0/mu0)^2)),
  u__1 = ((x,t__0,t__1) -> -1/n0/Gamma^2*(v0+u0)/(1+u0*v0)*n1(x+v0*t__0,t__1)+U1)}
):

## Replace argument with left-moving coordinate
result_gen := subs((-u0*(d-1)/(-u0^2+d)+1/2*AA*n0^2*u0/Gamma/P0/ (d+1)/(1-u0^2/d)+1/2/(1-u0^2/d)/Gamma^2/d^(1/2)*(4+4*AA*d*Gamma*n0^2/P0/(d+1)+
AA^2*d*Gamma^2*n0^4*u0^2/P0^2/(d+1)^2)^(1/2))*t__0+x=X,%):

## Cleaner form of KdV
# Define KdV-Burgers eq
KdVB := -(A*D[2](n1)(X,t__1)+F*D[1](n1)(X,t__1)+B*n1(X,t__1)*D[1](n1)(X,t__1) +C*D[1,1,1](n1)(X,t__1) + G*D[1,1](n1)(X,t__1)):
KdVB__deriv := diff(KdVB,X):
# Define for conventience
U2 := u__2(x,t__0,t__1):
# Define eqn for higher order terms
HOT := Gamma^4*(d+1)*P0*(d-u0^2)*(-v0p*v0m*diff(U2,x$2)+(v0p+v0m)*diff(U2,x,t__0)-diff(U2,t__0$2)):
# Add higher order terms to KdVB to get full (n1,u1,etc as well as n2,u2,etc
# terms), cleaner compat equations
diff(HOT,t__0)+u0*diff(HOT,x)-Fermi/2*Gamma*C__0/C__1*sigma_Q/ee^2*mu0^3/T0^2*(d+1)/n0*(diff(HOT,x$2)+2*u0*diff(HOT,x,t__0)+u0^2*diff(HOT,t__0$2))
  =(u0+v0)*diff(KdVB__deriv,X)-(1+u0*v0)^2*Fermi/2*Gamma*C__0/C__1*sigma_Q/ee^2*mu0^3/T0^2*(d+1)/n0*diff(KdVB__deriv,X$2)
  +(1+u0*v0)^3*Fermi/2*Gamma^2*C__0/C__1*sigma_Q/ee^2*mu0^3/T0^2*(d+1)/n0*diff(n1(X,t__1),X$5)*AA^2*d*n0*sigma_Q/ee^2:

convert(%,D):
eval['recurse'](%, coefficients):

compat_gen := %:

# Compare to cleaner equations
result_gen - compat_gen:
lhs(%)-rhs(%)=0:

# We need the definitions for both left and right moving waves
eval(%, {
v0p = -u0*(d-1)/(d-u0^2) +AA*n0^2*u0/(2*Gamma*P0*(d+1)*(1-u0^2/d)) + 1/(1-u0^2/d)/Gamma^2/sqrt(d)*sqrt(1+AA*d*Gamma*n0^2/P0/(d+1) + AA^2*d*Gamma^2*n0^4*u0^2/4/P0^2/(d+1)^2),
v0m = -u0*(d-1)/(d-u0^2) +AA*n0^2*u0/(2*Gamma*P0*(d+1)*(1-u0^2/d)) - 1/(1-u0^2/d)/Gamma^2/sqrt(d)*sqrt(1+AA*d*Gamma*n0^2/P0/(d+1) + AA^2*d*Gamma^2*n0^4*u0^2/4/P0^2/(d+1)^2)}):

eval(%, v0 = -u0*(d-1)/(d-u0^2) +AA*n0^2*u0/(2*Gamma*P0*(d+1)*(1-u0^2/d)) + 1/(1-u0^2/d)/Gamma^2/sqrt(d)*sqrt(1+AA*d*Gamma*n0^2/P0/(d+1) + AA^2*d*Gamma^2*n0^4*u0^2/4/P0^2/(d+1)^2)):
eval(%, Gamma = 1/sqrt(1-u0^2)):

radnormal(%):
expand(%):
CodeTools:-Test(%, 0=0, label="Check cleaner form of KdV (w/o assuming right-moving)", quiet=true):

## Generate solution

## General form of solution to KdV in co-moving frame
#KdV := 0 = -v*A*D(f)(x) + B*f(x)*D(f)(x) + C*D[1,1,1](f)(x):
#f(x) = 3*v*A/B*sech(sqrt(v*A/C)/2*x)^2:
#verify(pdetest(%, KdV),0);

## General form of solution to KdV in stationary frame
#KdV := 0 = A*D[2](f)(x,t)+F*D[1](f)(x,t) + B*f(x,t)*D[1](f)(x,t) + C*D[1,1,1](f)(x,t):
#f(x,t) = v*sech(sqrt(v*B/12/C)*(x - (v*B/3/A+F/A)*t))^2:
#f(x,t) = v*sech(sqrt(v*B/12/C)*(x))^2 - v/3:
#verify(pdetest(%, KdV),0);

## General form of solution to KdV Burgers
#KdVBurgers := C*D[1,1,1](n1)(X,t) +A*D[2](n1)(X,t) +B*n1(X,t)*D[1](n1)(X,t) +G*D[1,1](n1)(X,t):
#n1(X,t) = 3*G^2/25/B/C*(sech(-G/C/10*X-3*G^3/125/A/C^2*t)^2-2*tanh(-G/C/10*X-3*G^3/125/A/C^2*t)-2):
#verify(pdetest(%, KdVBurgers),0);

## Dissipationless
#sol := eval(3*v*A/B*sech(sqrt(v*A/C)/2*(X - (v+F/A)*t__1))^2, %):
#coefficients := eval(coefficients, {sigma_Q=0,eta=0,zeta=0}):

# Dissipative
## Plus
#sol := eval(3*G^2/25/B/C*(sech(-G/C/10*X+(F*G/10/C/A+3*G^3/125/A/C^2)*t__1)^2-2*tanh(-G/C/10*X+(F*G/10/C/A+3*G^3/125/A/C^2)*t__1)+2),%):
# Minus
sol := eval(3*G^2/25/B/C*(sech(-G/C/10*X+(F*G/10/C/A-3*G^3/125/A/C^2)*t__1)^2-2*tanh(-G/C/10*X+(F*G/10/C/A-3*G^3/125/A/C^2)*t__1)-2),%):

# Apply coefficients
sol := eval['recurse'](sol, coefficients):

# Print -G to match notation in paper
{A_ = A, B_ = B, C_ = C, G_ = -G, u0_=u0, v0_ = v0, AA_ = AA, d1_= d1, n0_=n0,
T0_ = T0, P0_ = P0, mu0_ = mu0, sigma_Q_/ee_^2 = sigma_Q/ee^2, G_/sqrt(B_*C_) = G/sqrt(B*C)}:
eval(%, coefficients):
eval(%, {u0=0,
  v0 = 1/sqrt(d)*sqrt(1+d*AA*n0^2/P0/(d+1))
}):
#eval['recurse'](%, {v0=0,
#  u0=1/sqrt(d)*sqrt(1-lambda^2*d/2 + lambda*d*sqrt(1-1/d + lambda^2/4)),
#  lambda=AA*n0^2/P0/(d+1)
#}):
eval(%, AA=4*Pi*alpha*hbar*cc*d1*d2/kappa/(d1+d2)):
eval(%, Gamma = 1/sqrt(1-u0^2)):
eval(%, u0 = 0):
# Calculate values of nondimensional parameters (denoted by primes in comments)
eval['recurse'](%, {
  # Define units
  l__ee = 1, # normalize electron mean-free path 100 nm (Lucas2018hydrodynamics)
  v__F = 1, # normalize Fermi velocity 1e8cm/s
  k__B = 1, # normalize boltzmann constant
  hbar = 1, # normalize planck's constant
  # Define conversion factors
  l__conv = 1e-5, # (100  nm)/(1 cm) = 1e-5 convert cm to l__ee
  K__conv = 4.37, # k_B/(hbar*c) = 437/K/cm
  # Define other physical constants
  epsilon0 = 8.85e-14/l__conv, # vacuum permitivity in F/cm
  k__e = 1/4/Pi/epsilon0,  # Coulomb constant in SI units
  cc=300*v__F, # speed of light 3e10 cm/s = 300*v_F
  alpha=1/137, # fine structure constant
  ee=sqrt(hbar*cc*alpha/k__e), # e = sqrt(alpha hbar c/k__e)
  # Dimensionless parameters
  d=2, # dimension
  epsilon_var=0.01, # magnitude of perturbation
  kappa=15, # dielectric constant (dimensioneless)
  # Specify parameters
  d1=3e-3/l__conv*epsilon_var^(5/4), # 3e-3cm = 30um gate distance (usually 3um: https://doi.org/10.1103/PhysRevLett.114.016603)
  d2=3e-3/l__conv*epsilon_var^(5/4), # 3e-3cm = 30um gate distance (usually 3um: https://doi.org/10.1103/PhysRevLett.114.016603)
  n0=1e8*l__conv^2*epsilon_var^(-1),  # 1e8 cm^-2 (10.1088/1361-648X/aaa274)
  T0=30*cc/v__F*K__conv*l__conv*epsilon_var^(-1/4), # 25 K: T0' = (k__B T0)/(hbar v__F)*l__ee = (k__B T0)/(hbar c)*(c/v__F)*(1 cm)*l_ee/(1 cm) = T0*K__conv*l__conv*(c/v__F)
  # Parameters in terms of other parameters
  P0=T0^3*3*Zeta(3)/Pi,  # P0' = (k_B T0)^3/(hbar v_F)^3*l__ee^3*3*Zeta(3)/Pi = T0'^3*3*Zeta(3)/Pi
  mu0=Pi*n0/4/ln(2)/T0, # mu0' = n0/(k_B T0)*(hbar v__F)^2*Pi/4/ln(2)/(hbar v__F)*l__ee = n0'/T0'*Pi/4/ln(2)
  sigma_Q = ee^2*0.76/32/Pi*ln(1e4*cc/v__F*K__conv*l__conv*epsilon_var^(-1/4)/T0)^2*epsilon_var^(-1/2), # sigma_Q' = sigma_Q*hbar/ee^2 = 0.76/32/Pi*ln(1e4 K/T0)^2 = 0.76/32/Pi*ln(1e4*cc/v__F*K__conv*l__conv*epsilon_var^(-1/4)/T0)^2 (https://doi.org/10.1103/PhysRevB.78.085416)
  zeta=0,
  eta=0
}):
#print(%):
#print(evalf(%)):

# Verify solution
eval(KdVB,n1 = unapply(sol,X,t__1)):
eval(%, coefficients):
verify(%,0,simplify):
CodeTools:-Test(%, true, label="Verify Soliton Solution", quiet=true):

# Show soliton
print(`Soliton Solution`):
print(sol):
