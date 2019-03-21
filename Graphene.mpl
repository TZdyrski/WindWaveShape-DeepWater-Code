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
## Put in factors of epsilon (see writeup for meaning of m, p, q, etc)
#PDEs := eval(convert(PDEs,diff), {
#  n(X) = epsilon^(q*d/2-p*d/2+m*(d+1)/4+abs(m)*(d+1)/4+eta_order*d/2-sigma_Q_order*d/2)*n(X),
#  u(X) = u(X), # Note: u_0(X) = u_0 ~ 1, but u_1(X) ~ epsilon as expected
#  e(X) = epsilon^(q*(d+1)/2-p*(d+1)/2+m*(d+1)/4+abs(m)*(d+1)/4+eta_order*(d+1)/2-sigma_Q_order*(d+1)/2)*e(X),
#  P(X) = epsilon^(q*(d+1)/2-p*(d+1)/2+m*(d+1)/4+abs(m)*(d+1)/4+eta_order*(d+1)/2-sigma_Q_order*(d+1)/2)*P(X),
#  chempot_on_temp(X) = epsilon^(m/2)*chempot_on_temp(X),
#  temp(X) = epsilon^(q/2-p/2+abs(m)/2+eta_order/2-sigma_Q_order/2)*temp(X),
#  AA = epsilon^(q*(-d+1)/2+p*(d-1)/2-m*(d+1)/4-abs(m)*(d+1)/4-eta_order*(d-1)/2+sigma_Q_order*(d-1)/2)*AA, # O(AA) = O(d_i)*O(AA=4\pi/\kappa from notes); this notation matches write-up
#  phi(X) = epsilon^(q/2-p/2+eta_order/2-sigma_Q_order/2)*phi(X), # O(phi) = O(n)*O(AA) = O(n)*O(d_i)*O(AA=4\pi/\kappa from notes)
#  ':-diff' = ((f,dt) -> epsilon^(1+q*(d+1)/2-p*(d-1)/2+m*(d+1)/4+abs(m)*(d+1)/4+eta_order*(d-1)/2-sigma_Q_order*(d+1)/2)*':-diff'(f,dt)),
#  s(X) = epsilon^(eta_order+1+q*d/2+p*(-d+2)/2+m*(d+1)/4+abs(m)*(d-1)/4+eta_order*(d-2)/2-sigma_Q_order*d/2-1+2-p+min(p,p+zeta_order-eta_order,q,q+m/2+abs(m)/2,q+m+abs(m)))*s(X), # order(s) = order(eta*diff/T*epsilon^(-1+2-p+min(p,p+zeta_order-eta_order,q,q+m/2+abs(m)/2,q+m+abs(m)); see writeup, and note that the -1 comes from the fact that order(partial_x s) = epsilon*order(partial)*order(s), with order(partial_x s) given in the writeup
#  sigma_Q = epsilon^(sigma_Q_order)*sigma_Q,
#  eta = epsilon^(eta_order)*eta,
#  zeta = epsilon^(zeta_order)*zeta
#}):
#
## Remove common factors of epsilon
#PDEs := expand([
#  PDEs[1]/epsilon^(1+q*(2*d+1)/2-p*(d*2-1)/2+m*(d+1)/2+abs(m)*(d+1)/2+eta_order*(2*d-1)/2-sigma_Q_order*(2*d+1)/2), # divide by order(partial_x) order(n) order(u)
#  PDEs[2]/epsilon^(1+q*(d+1)-p*d+m*(d+1)/2+abs(m)*(d+1)/2+eta_order*d-sigma_Q_order*(d+1)), # divide by order(partial_x) order(P) order(u)
#  PDEs[3]/epsilon^(1+q*(d+1)-p*d+m*(d+1)/2+abs(m)*(d+1)/2+eta_order*d-sigma_Q_order*(d+1)), # divide by order(partial_x) order(P) order(u)
#  PDEs[4]/epsilon^(eta_order+1+q*(2*d+1)/2+p*(-2*d+3)/2+m*(d+1)/2+abs(m)*d/2+eta_order*(2*d-3)/2-sigma_Q_order*(2*d+1)/2-1+2-p+min(p,p+zeta_order-eta_order,q,q+m/2+abs(m)/2,q+m+abs(m))) # divide by order(s)*order(partial_x)/eps ; Note: we want an extra factor of eps multiplying partial_x (s) since order(partial_x s) = eps order(partial_x) order(s), but all the other terms are quadratic, so for eg. order( (partial_x n)^2 ) = eps^2 order(partial_x)^2 order(n)^2
#  ]):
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
   nondim_orders::Or(list,set)(name=numeric):={m=1,p=0,q=0,sigma_Q_order=0,eta_order=0,zeta_order=0}, # List or set of the form name=numeric with a name for each of the following: {m,p,q,sigma_Q_order,eta_order,zeta_order} ; additionally, m must be a non-zero integer, and p and q must be non-negative integers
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
[1/ee*epsilon/(epsilon^(q*d))*(epsilon^(1/2*q))^2*epsilon^(p*d)*epsilon^(1/2*p)
/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*
abs(m)))/(epsilon^(eta_order*d))*epsilon^(-1/2*eta_order)*epsilon^(
sigma_Q_order*d)*(epsilon^(-1/2*sigma_Q_order))^2*(epsilon^(1/2*q*d))^2*(
epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*
abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-\
1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),t)*u(x,t)*epsilon^(-1/2*p)*epsilon^(1/2
*eta_order)*diff(phi(x,t),x)*epsilon^sigma_Q_order*sigma_Q+1/ee*epsilon/(
epsilon^(q*d))*(epsilon^(1/2*q))^2*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*
m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(
epsilon^(eta_order*d))*epsilon^(-1/2*eta_order)*epsilon^(sigma_Q_order*d)*(
epsilon^(-1/2*sigma_Q_order))^2*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(
epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1
/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*
diff(u(x,t),t)*Gamma(x,t)*epsilon^(-1/2*p)*epsilon^(1/2*eta_order)*diff(phi(x,t
),x)*epsilon^sigma_Q_order*sigma_Q-2/ee^2*epsilon/(epsilon^(q*d))*(epsilon^(1/2
*q))^2*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*abs(m)*d
))/(epsilon^(eta_order*d))*epsilon^(-1/2*eta_order)*epsilon^(sigma_Q_order*d)*(
epsilon^(-1/2*sigma_Q_order))^2*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(
epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1
/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*
diff(u(x,t),x)*epsilon^(-1/2*p)*epsilon^(1/2*eta_order)*temp(x,t)*diff(
chempot_on_temp(x,t),x)*u(x,t)*Gamma(x,t)^2*epsilon^sigma_Q_order*sigma_Q-2/ee^
2*epsilon/(epsilon^(q*d))*(epsilon^(1/2*q))^2*epsilon^(p*d)*epsilon^(1/2*p)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(-1
/2*eta_order)*epsilon^(sigma_Q_order*d)*(epsilon^(-1/2*sigma_Q_order))^2*(
epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4
*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),x)*epsilon^(
-1/2*p)*epsilon^(1/2*eta_order)*temp(x,t)*diff(chempot_on_temp(x,t),x)*u(x,t)^2
*Gamma(x,t)*epsilon^sigma_Q_order*sigma_Q-2/ee^2*epsilon/(epsilon^(q*d))*(
epsilon^(1/2*q))^2*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(
1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(-1/2*eta_order)*epsilon^(
sigma_Q_order*d)*(epsilon^(-1/2*sigma_Q_order))^2*(epsilon^(1/2*q*d))^2*(
epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*
abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-\
1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),x)*epsilon^(-1/2*p)*epsilon^(1/2*
eta_order)*temp(x,t)*u(x,t)*Gamma(x,t)*diff(chempot_on_temp(x,t),t)*epsilon^
sigma_Q_order*sigma_Q-2/ee^2*epsilon/(epsilon^(q*d))*(epsilon^(1/2*q))^2*
epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*abs(m)*d))/(
epsilon^(eta_order*d))*epsilon^(-1/2*eta_order)*epsilon^(sigma_Q_order*d)*(
epsilon^(-1/2*sigma_Q_order))^2*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(
epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1
/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*
diff(Gamma(x,t),t)*epsilon^(-1/2*p)*epsilon^(1/2*eta_order)*temp(x,t)*diff(
chempot_on_temp(x,t),x)*u(x,t)*Gamma(x,t)*epsilon^sigma_Q_order*sigma_Q+1/ee*
epsilon/(epsilon^(q*d))*(epsilon^(1/2*q))^2*epsilon^(p*d)*epsilon^(1/2*p)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(-1/2*eta_order)*epsilon^(sigma_Q_order*d
)*(epsilon^(-1/2*sigma_Q_order))^2*u(x,t)*Gamma(x,t)*(epsilon^(1/2*q*d))^2*(
epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*
abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-\
1/2*sigma_Q_order*d))^2*epsilon^(-1/2*p)*epsilon^(1/2*eta_order)*diff(diff(phi(
x,t),t),x)*epsilon^sigma_Q_order*sigma_Q-1/ee^2*epsilon/(epsilon^(q*d))*(
epsilon^(1/2*q))^2*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(
1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(-1/2*eta_order)*epsilon^(
sigma_Q_order*d)*(epsilon^(-1/2*sigma_Q_order))^2*Gamma(x,t)^2*(epsilon^(1/2*q*
d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon
^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(
epsilon^(-1/2*sigma_Q_order*d))^2*diff(chempot_on_temp(x,t),t)*epsilon^(-1/2*p)
*epsilon^(1/2*eta_order)*diff(temp(x,t),t)*epsilon^sigma_Q_order*sigma_Q-1/ee^2
*epsilon/(epsilon^(q*d))*(epsilon^(1/2*q))^2*epsilon^(p*d)*epsilon^(1/2*p)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(-1
/2*eta_order)*epsilon^(sigma_Q_order*d)*(epsilon^(-1/2*sigma_Q_order))^2*
epsilon^(-1/2*p)*epsilon^(1/2*eta_order)*temp(x,t)*Gamma(x,t)^2*(epsilon^(1/2*q
*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(
epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^
2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(diff(chempot_on_temp(x,t),t),t)*
epsilon^sigma_Q_order*sigma_Q-1/ee^2*epsilon/(epsilon^(q*d))*(epsilon^(1/2*q))^
2*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*abs(m)*d))/(
epsilon^(eta_order*d))*epsilon^(-1/2*eta_order)*epsilon^(sigma_Q_order*d)*(
epsilon^(-1/2*sigma_Q_order))^2*epsilon^(-1/2*p)*epsilon^(1/2*eta_order)*temp(x
,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon
^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(diff(chempot_on_temp(x,
t),x),x)*epsilon^sigma_Q_order*sigma_Q+1/ee^2*epsilon/(epsilon^(q*d))*(epsilon^
(1/2*q))^2*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*abs(
m)*d))/(epsilon^(eta_order*d))*epsilon^(-1/2*eta_order)*epsilon^(sigma_Q_order*
d)*(epsilon^(-1/2*sigma_Q_order))^2*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^
2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon
^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))
^2*diff(chempot_on_temp(x,t),t)*epsilon^(-1/2*p)*epsilon^(1/2*eta_order)*diff(
temp(x,t),t)*epsilon^sigma_Q_order*sigma_Q-1/ee^2*epsilon/(epsilon^(q*d))*(
epsilon^(1/2*q))^2*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(
1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(-1/2*eta_order)*epsilon^(
sigma_Q_order*d)*(epsilon^(-1/2*sigma_Q_order))^2*(epsilon^(1/2*q*d))^2*(
epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*
abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-\
1/2*sigma_Q_order*d))^2*diff(chempot_on_temp(x,t),x)*epsilon^(-1/2*p)*epsilon^(
1/2*eta_order)*diff(temp(x,t),x)*epsilon^sigma_Q_order*sigma_Q+1/ee^2*epsilon/(
epsilon^(q*d))*(epsilon^(1/2*q))^2*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*
m*d))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(-1/2*eta_order)
*epsilon^(sigma_Q_order*d)*(epsilon^(-1/2*sigma_Q_order))^2*epsilon^(-1/2*p)*
epsilon^(1/2*eta_order)*temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*
(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(
1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*diff(diff(chempot_on_temp(x,t),t),t)*epsilon^sigma_Q_order*sigma_Q+1/(epsilon^
(q*d))*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)
*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*(
epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4
*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),x)*u(x,t)*n(
x,t)+1/(epsilon^(q*d))*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(
epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^
(sigma_Q_order*d)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*
d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(
epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(u(x,t),x)*
Gamma(x,t)*n(x,t)+1/(epsilon^(q*d))*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^
(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d)
)*epsilon^(sigma_Q_order*d)*u(x,t)*Gamma(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-\
1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^
2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*diff(n(x,t),x)-1/ee^2*epsilon/(epsilon^(q*d))*(epsilon^(1/2
*q))^2*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*abs(m)*d
))/(epsilon^(eta_order*d))*epsilon^(-1/2*eta_order)*epsilon^(sigma_Q_order*d)*(
epsilon^(-1/2*sigma_Q_order))^2*u(x,t)*Gamma(x,t)^2*(epsilon^(1/2*q*d))^2*(
epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*
abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-\
1/2*sigma_Q_order*d))^2*diff(chempot_on_temp(x,t),t)*epsilon^(-1/2*p)*epsilon^(
1/2*eta_order)*diff(temp(x,t),x)*epsilon^sigma_Q_order*sigma_Q-1/ee^2*epsilon/(
epsilon^(q*d))*(epsilon^(1/2*q))^2*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*
m*d))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(-1/2*eta_order)
*epsilon^(sigma_Q_order*d)*(epsilon^(-1/2*sigma_Q_order))^2*(epsilon^(1/2*q*d))
^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1
/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon
^(-1/2*sigma_Q_order*d))^2*diff(chempot_on_temp(x,t),x)*u(x,t)*Gamma(x,t)^2*
epsilon^(-1/2*p)*epsilon^(1/2*eta_order)*diff(temp(x,t),t)*epsilon^
sigma_Q_order*sigma_Q-1/ee^2*epsilon/(epsilon^(q*d))*(epsilon^(1/2*q))^2*
epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*abs(m)*d))/(
epsilon^(eta_order*d))*epsilon^(-1/2*eta_order)*epsilon^(sigma_Q_order*d)*(
epsilon^(-1/2*sigma_Q_order))^2*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(
epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1
/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*
diff(u(x,t),x)*epsilon^(-1/2*p)*epsilon^(1/2*eta_order)*temp(x,t)*Gamma(x,t)^2*
diff(chempot_on_temp(x,t),t)*epsilon^sigma_Q_order*sigma_Q-1/ee^2*epsilon/(
epsilon^(q*d))*(epsilon^(1/2*q))^2*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*
m*d))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(-1/2*eta_order)
*epsilon^(sigma_Q_order*d)*(epsilon^(-1/2*sigma_Q_order))^2*(epsilon^(1/2*q*d))
^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1
/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon
^(-1/2*sigma_Q_order*d))^2*diff(u(x,t),t)*epsilon^(-1/2*p)*epsilon^(1/2*
eta_order)*temp(x,t)*diff(chempot_on_temp(x,t),x)*Gamma(x,t)^2*epsilon^
sigma_Q_order*sigma_Q-2/ee^2*epsilon/(epsilon^(q*d))*(epsilon^(1/2*q))^2*
epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*abs(m)*d))/(
epsilon^(eta_order*d))*epsilon^(-1/2*eta_order)*epsilon^(sigma_Q_order*d)*(
epsilon^(-1/2*sigma_Q_order))^2*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(
epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1
/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*
diff(Gamma(x,t),t)*epsilon^(-1/2*p)*epsilon^(1/2*eta_order)*temp(x,t)*Gamma(x,t
)*diff(chempot_on_temp(x,t),t)*epsilon^sigma_Q_order*sigma_Q-1/ee^2*epsilon/(
epsilon^(q*d))*(epsilon^(1/2*q))^2*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*
m*d))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(-1/2*eta_order)
*epsilon^(sigma_Q_order*d)*(epsilon^(-1/2*sigma_Q_order))^2*(epsilon^(1/2*q*d))
^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1
/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon
^(-1/2*sigma_Q_order*d))^2*diff(chempot_on_temp(x,t),x)*u(x,t)^2*Gamma(x,t)^2*
epsilon^(-1/2*p)*epsilon^(1/2*eta_order)*diff(temp(x,t),x)*epsilon^
sigma_Q_order*sigma_Q+1/ee*epsilon/(epsilon^(q*d))*(epsilon^(1/2*q))^2*epsilon^
(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m
)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(-1/2*eta_order)*
epsilon^(sigma_Q_order*d)*(epsilon^(-1/2*sigma_Q_order))^2*(epsilon^(1/2*q*d))^
2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/
4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^
(-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),x)*epsilon^(-1/2*p)*epsilon^(1/2*
eta_order)*diff(phi(x,t),x)*epsilon^sigma_Q_order*sigma_Q-1/ee^2*epsilon/(
epsilon^(q*d))*(epsilon^(1/2*q))^2*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*
m*d))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(-1/2*eta_order)
*epsilon^(sigma_Q_order*d)*(epsilon^(-1/2*sigma_Q_order))^2*epsilon^(-1/2*p)*
epsilon^(1/2*eta_order)*temp(x,t)*u(x,t)^2*Gamma(x,t)^2*(epsilon^(1/2*q*d))^2*(
epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*
abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-\
1/2*sigma_Q_order*d))^2*diff(diff(chempot_on_temp(x,t),x),x)*epsilon^
sigma_Q_order*sigma_Q-2/ee^2*epsilon/(epsilon^(q*d))*(epsilon^(1/2*q))^2*
epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*abs(m)*d))/(
epsilon^(eta_order*d))*epsilon^(-1/2*eta_order)*epsilon^(sigma_Q_order*d)*(
epsilon^(-1/2*sigma_Q_order))^2*epsilon^(-1/2*p)*epsilon^(1/2*eta_order)*temp(x
,t)*u(x,t)*Gamma(x,t)^2*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(
1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)
))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(diff
(chempot_on_temp(x,t),t),x)*epsilon^sigma_Q_order*sigma_Q+1/ee*epsilon/(epsilon
^(q*d))*(epsilon^(1/2*q))^2*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(
epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(
eta_order*d))*epsilon^(-1/2*eta_order)*epsilon^(sigma_Q_order*d)*(epsilon^(-1/2
*sigma_Q_order))^2*Gamma(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(
epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1
/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*
epsilon^(-1/2*p)*epsilon^(1/2*eta_order)*diff(diff(phi(x,t),x),x)*epsilon^
sigma_Q_order*sigma_Q+1/(epsilon^(q*d))*epsilon^(p*d)/(epsilon^(1/2*m*d))/(
epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)*Gamma(x,t)*(epsilon^(1/2*q*d))^2*(
epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*
abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-\
1/2*sigma_Q_order*d))^2*diff(n(x,t),t)+1/(epsilon^(q*d))*epsilon^(p*d)/(epsilon
^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(
epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*(epsilon^(1/2*q*d))^2*(epsilon
^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d
))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*diff(Gamma(x,t),t)*n(x,t) = 0, 2/d*epsilon/(epsilon^(q*d))/
(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*
abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^
2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/
4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(u(x,t),t),x)*u(x,t)^2*Gamma(x,t)^5*
epsilon^eta_order*eta+2/d*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(
diff(Gamma(x,t),t),t)*u(x,t)^2*Gamma(x,t)^4*epsilon^eta_order*eta+6/d*epsilon/(
epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/
(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon
^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q)
)^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(
1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(x,t),x)^2*u(x,t)^2*Gamma(x,t)^5*
epsilon^eta_order*eta-2/d*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(
Gamma(x,t),x)*diff(u(x,t),t)*Gamma(x,t)^4*epsilon^eta_order*eta+4/d*epsilon/(
epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/
(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon
^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q)
)^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(
1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),x)*diff(u(x,t),t)*Gamma(x,t)^
2*epsilon^eta_order*eta+16/d*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/
(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*
abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^
sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*
(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs
(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2
*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order)
)^2*diff(u(x,t),x)*diff(Gamma(x,t),t)*Gamma(x,t)^2*epsilon^eta_order*eta+4/d*
epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^
(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d)
)*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(
epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d
))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(
epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(u(x,t),x),x)*u(x
,t)*Gamma(x,t)^3*epsilon^eta_order*eta-4/d*epsilon/(epsilon^(q*d))/(epsilon^q)*
epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(
epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon
^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2
*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*
abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-\
1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*
sigma_Q_order))^2*diff(diff(Gamma(x,t),t),x)*u(x,t)*Gamma(x,t)^4*epsilon^
eta_order*eta+4/d*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1
/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(
epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon
^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(
epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1
/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(
epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(
Gamma(x,t),x),x)*u(x,t)^2*Gamma(x,t)^2*epsilon^eta_order*eta+8/d*epsilon/(
epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/
(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon
^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q)
)^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(
1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),x)^2*u(x,t)^4*Gamma(x,t)^3*
epsilon^eta_order*eta+8/d*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(
diff(Gamma(x,t),t),x)*u(x,t)*Gamma(x,t)^2*epsilon^eta_order*eta-12/d*epsilon/(
epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/
(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon
^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q)
)^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(
1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(x,t),x)*diff(Gamma(x,t),t)*Gamma(x,t)^
4*epsilon^eta_order*eta+2/d*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(
diff(Gamma(x,t),x),x)*u(x,t)^4*Gamma(x,t)^4*epsilon^eta_order*eta+2/d*epsilon/(
epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/
(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon
^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q)
)^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(
1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(u(x,t),x),x)*u(x,t)^3*Gamma(x,t)^5*
epsilon^eta_order*eta+4/d*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(
diff(Gamma(x,t),t),x)*u(x,t)^3*Gamma(x,t)^4*epsilon^eta_order*eta-10*epsilon/(
epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/
(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon
^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q)
)^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(
1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),x)*diff(Gamma(x,t),t)*u(x,t)*
Gamma(x,t)*epsilon^eta_order*eta-5*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^
(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(
1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^
sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*
(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs
(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2
*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order)
)^2*diff(Gamma(x,t),x)*diff(u(x,t),x)*u(x,t)*Gamma(x,t)^2*epsilon^zeta_order*
zeta-4*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(
epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d
))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1
/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m))
)^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),x)*diff(
Gamma(x,t),t)*u(x,t)*Gamma(x,t)*epsilon^zeta_order*zeta+8/d*epsilon/(epsilon^(q
*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(
1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^
2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/
4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),t)^2*u(x,t)^2*Gamma(x,t)^3*
epsilon^eta_order*eta-8/d*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(
Gamma(x,t),x)^2*u(x,t)^2*Gamma(x,t)^3*epsilon^eta_order*eta+8/d*epsilon/(
epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/
(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon
^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q)
)^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(
1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),x)^2*u(x,t)^2*Gamma(x,t)*
epsilon^eta_order*eta-2/d*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(
diff(Gamma(x,t),x),x)*u(x,t)^2*Gamma(x,t)^4*epsilon^eta_order*eta-2/d*epsilon/(
epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/
(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon
^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q)
)^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(
1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(u(x,t),x),x)*u(x,t)*Gamma(x,t)^5*
epsilon^eta_order*eta-16*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(
Gamma(x,t),x)*diff(Gamma(x,t),t)*u(x,t)^3*Gamma(x,t)^3*epsilon^eta_order*eta-16
*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon
^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d
))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(
epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d
))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(
epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),x)*diff(u(
x,t),t)*u(x,t)^2*Gamma(x,t)^4*epsilon^eta_order*eta-16*epsilon/(epsilon^(q*d))/
(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*
abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^
2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/
4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(x,t),x)*diff(Gamma(x,t),t)*u(x,t)^2*
Gamma(x,t)^4*epsilon^eta_order*eta-8*epsilon/(epsilon^(q*d))/(epsilon^q)*
epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(
epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon
^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2
*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*
abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-\
1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*
sigma_Q_order))^2*diff(u(x,t),x)*diff(u(x,t),t)*u(x,t)*Gamma(x,t)^5*epsilon^
eta_order*eta+3*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2
*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(
epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon
^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(
epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1
/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(
epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x
,t),x)*diff(u(x,t),t)*u(x,t)^2*Gamma(x,t)^2*epsilon^eta_order*eta+3*epsilon/(
epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/
(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon
^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q)
)^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(
1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(x,t),x)*diff(Gamma(x,t),t)*u(x,t)^2*
Gamma(x,t)^2*epsilon^eta_order*eta+2*epsilon/(epsilon^(q*d))/(epsilon^q)*
epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(
epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon
^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2
*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*
abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-\
1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*
sigma_Q_order))^2*diff(u(x,t),x)*diff(u(x,t),t)*u(x,t)*Gamma(x,t)^3*epsilon^
eta_order*eta-12*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/
2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(
epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon
^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(
epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1
/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(
epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x
,t),x)*diff(u(x,t),x)*u(x,t)*Gamma(x,t)^2*epsilon^eta_order*eta+4*epsilon/(
epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/
(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon
^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q)
)^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(
1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),x)*diff(u(x,t),x)*u(x,t)*
Gamma(x,t)^4*epsilon^eta_order*eta+2*epsilon/(epsilon^(q*d))/(epsilon^q)*
epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(
epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon
^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2
*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*
abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-\
1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*
sigma_Q_order))^2*diff(Gamma(x,t),x)*diff(Gamma(x,t),t)*u(x,t)^3*Gamma(x,t)*
epsilon^eta_order*eta+16*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(
Gamma(x,t),x)*diff(Gamma(x,t),t)*u(x,t)*Gamma(x,t)^3*epsilon^eta_order*eta-14*
epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^
(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d)
)*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(
epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d
))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(
epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),t)*diff(u(
x,t),t)*u(x,t)*Gamma(x,t)^4*epsilon^eta_order*eta+10*epsilon/(epsilon^(q*d))/(
epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*
abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^
2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/
4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),t)*diff(u(x,t),t)*u(x,t)*
Gamma(x,t)^2*epsilon^eta_order*eta-18*epsilon/(epsilon^(q*d))/(epsilon^q)*
epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(
epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon
^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2
*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*
abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-\
1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*
sigma_Q_order))^2*diff(Gamma(x,t),x)*diff(u(x,t),x)*u(x,t)^3*Gamma(x,t)^4*
epsilon^eta_order*eta+epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(
Gamma(x,t),x)*diff(u(x,t),t)*epsilon^eta_order*eta+epsilon/(epsilon^(q*d))/(
epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*
abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^
2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/
4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(x,t),x)*diff(Gamma(x,t),t)*epsilon^
eta_order*eta+2/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(
epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d
))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*epsilon^(1/2*p)*(epsilon^(1/4*m
*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*
(epsilon^(1/2*eta_order*d))^2*epsilon^(-1/2*eta_order)*(epsilon^(-1/2*
sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),t)*epsilon
^(-1/2*p)*epsilon^(1/2*eta_order)*e(x,t)*Gamma(x,t)+2/(epsilon^(q*d))/(epsilon^
q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))
/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*
epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*
p*d))^2*epsilon^(1/2*p)*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4
*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*epsilon^(-\
1/2*eta_order)*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order)
)^2*diff(Gamma(x,t),t)*epsilon^(-1/2*p)*epsilon^(1/2*eta_order)*P(x,t)*Gamma(x,
t)-epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(
epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d
))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1
/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m))
)^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(u(x,t),t),x)*
Gamma(x,t)^3*epsilon^zeta_order*zeta-epsilon/(epsilon^(q*d))/(epsilon^q)*
epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(
epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon
^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2
*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*
abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-\
1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*
sigma_Q_order))^2*diff(diff(Gamma(x,t),t),t)*Gamma(x,t)^2*epsilon^zeta_order*
zeta+1/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(
1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))
*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon
^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*epsilon^(1/2*p)*(epsilon^(1/4*m*d))^2*(
epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon
^(1/2*eta_order*d))^2*epsilon^(-1/2*eta_order)*(epsilon^(-1/2*sigma_Q_order*d))
^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(x,t),x)*epsilon^(-1/2*p)*epsilon^(1/
2*eta_order)*e(x,t)*Gamma(x,t)^2+1/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*epsilon^(1/2*p)
*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^
(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*epsilon^(-1/2*eta_order)*(epsilon
^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(x,t),x)*
epsilon^(-1/2*p)*epsilon^(1/2*eta_order)*P(x,t)*Gamma(x,t)^2+1/(epsilon^(q*d))/
(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*
abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^
2*(epsilon^(-1/2*p*d))^2*epsilon^(1/2*p)*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m)
)^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order
*d))^2*epsilon^(-1/2*eta_order)*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1
/2*sigma_Q_order))^2*epsilon^(-1/2*p)*epsilon^(1/2*eta_order)*diff(e(x,t),x)*u(
x,t)*Gamma(x,t)^2+1/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d
))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d
))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*epsilon^(1/2*p)*(epsilon^(1/4*m
*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*
(epsilon^(1/2*eta_order*d))^2*epsilon^(-1/2*eta_order)*(epsilon^(-1/2*
sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*epsilon^(-1/2*p)*epsilon^(
1/2*eta_order)*diff(P(x,t),x)*u(x,t)*Gamma(x,t)^2-2/d*epsilon/(epsilon^(q*d))/(
epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*
abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^
2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/
4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(Gamma(x,t),t),t)*epsilon^eta_order*
eta+epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(
epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d
))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1
/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m))
)^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),x)*diff(u(
x,t),t)*epsilon^zeta_order*zeta+epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*
d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2
*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^
sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*
(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs
(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2
*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order)
)^2*diff(u(x,t),x)*diff(Gamma(x,t),t)*epsilon^zeta_order*zeta-epsilon/(epsilon^
(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon
^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^
2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/
4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(u(x,t),t),x)*Gamma(x,t)^3*epsilon^
eta_order*eta+epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m
*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon
^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q
*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^
(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m
)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2
*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(Gamma(x,t),x),x
)*Gamma(x,t)^2*epsilon^eta_order*eta+epsilon/(epsilon^(q*d))/(epsilon^q)*
epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(
epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon
^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2
*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*
abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-\
1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*
sigma_Q_order))^2*diff(diff(Gamma(x,t),t),x)*u(x,t)*epsilon^eta_order*eta+8*
epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^
(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d)
)*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(
epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d
))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(
epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),t)^2*Gamma
(x,t)^3*epsilon^eta_order*eta+2*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*
d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2
*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^
sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*
(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs
(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2
*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order)
)^2*diff(u(x,t),t)^2*Gamma(x,t)^3*epsilon^eta_order*eta-2*epsilon/(epsilon^(q*d
))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/
2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^
2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/
4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(x,t),t)^2*Gamma(x,t)^5*epsilon^
eta_order*eta+epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m
*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon
^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q
*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^
(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m
)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2
*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(u(x,t),t),x)*
Gamma(x,t)*epsilon^eta_order*eta+2*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^
(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(
1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^
sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*
(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs
(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2
*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order)
)^2*diff(diff(Gamma(x,t),t),t)*Gamma(x,t)^4*epsilon^eta_order*eta-4*epsilon/(
epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/
(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon
^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q)
)^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(
1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(Gamma(x,t),t),t)*Gamma(x,t)^2*
epsilon^eta_order*eta-8*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(
Gamma(x,t),t)^2*Gamma(x,t)*epsilon^eta_order*eta-2*epsilon/(epsilon^(q*d))/(
epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*
abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^
2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/
4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),t)^2*Gamma(x,t)*epsilon^
zeta_order*zeta-2*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1
/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(
epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon
^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(
epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1
/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(
epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(x,t),
x)^2*Gamma(x,t)^3*epsilon^eta_order*eta+2*epsilon/(epsilon^(q*d))/(epsilon^q)*
epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(
epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon
^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2
*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*
abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-\
1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*
sigma_Q_order))^2*diff(Gamma(x,t),x)^2*Gamma(x,t)*epsilon^eta_order*eta-epsilon
/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m)
)/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*
epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^
(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(
epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon
^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order
*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(x,t),x)^2*Gamma(x,t)^3*epsilon^
zeta_order*zeta+epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2
*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(
epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon
^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(
epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1
/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(
epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(
Gamma(x,t),t),x)*u(x,t)*epsilon^zeta_order*zeta+epsilon/(epsilon^(q*d))/(
epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*
abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^
2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/
4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(u(x,t),t),x)*Gamma(x,t)*epsilon^
zeta_order*zeta+1/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))
/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d
))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*epsilon^(1/2*p)*(epsilon^(1/4*m
*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*
(epsilon^(1/2*eta_order*d))^2*epsilon^(-1/2*eta_order)*(epsilon^(-1/2*
sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*epsilon^(-1/2*p)*epsilon^(
1/2*eta_order)*diff(e(x,t),t)*Gamma(x,t)^2+1/(epsilon^(q*d))/(epsilon^q)*
epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(
epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon
^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2
*epsilon^(1/2*p)*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)
*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*epsilon^(-1/2*
eta_order)*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*
epsilon^(-1/2*p)*epsilon^(1/2*eta_order)*diff(P(x,t),t)*Gamma(x,t)^2-epsilon/(
epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/
(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon
^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q)
)^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(
1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(Gamma(x,t),x),x)*epsilon^eta_order*
eta+2*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(
epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d
))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1
/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m))
)^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(Gamma(x,t),t),t)
*epsilon^eta_order*eta+epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(
diff(Gamma(x,t),t),t)*epsilon^zeta_order*zeta-1/(epsilon^(q*d))/(epsilon^q)*
epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(
epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon
^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2
*epsilon^(1/2*p)*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)
*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*epsilon^(-1/2*
eta_order)*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*
epsilon^(-1/2*p)*epsilon^(1/2*eta_order)*diff(P(x,t),t)+20/d*epsilon/(epsilon^(
q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^
(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^
2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/
4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),x)*diff(u(x,t),x)*u(x,t)*
Gamma(x,t)^2*epsilon^eta_order*eta+16/d*epsilon/(epsilon^(q*d))/(epsilon^q)*
epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(
epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon
^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2
*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*
abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-\
1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*
sigma_Q_order))^2*diff(Gamma(x,t),x)*diff(Gamma(x,t),t)*u(x,t)*Gamma(x,t)*
epsilon^eta_order*eta+6/d*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(
Gamma(x,t),x)*diff(u(x,t),t)*u(x,t)^2*Gamma(x,t)^4*epsilon^eta_order*eta+4/d*
epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^
(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d)
)*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(
epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d
))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(
epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(x,t),x)*diff(u(x,t)
,t)*u(x,t)*Gamma(x,t)^5*epsilon^eta_order*eta+18/d*epsilon/(epsilon^(q*d))/(
epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*
abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^
2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/
4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),x)*diff(u(x,t),x)*u(x,t)^3*
Gamma(x,t)^4*epsilon^eta_order*eta+16/d*epsilon/(epsilon^(q*d))/(epsilon^q)*
epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(
epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon
^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2
*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*
abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-\
1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*
sigma_Q_order))^2*diff(Gamma(x,t),x)*diff(Gamma(x,t),t)*u(x,t)^3*Gamma(x,t)^3*
epsilon^eta_order*eta+16/d*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(
x,t),x)*diff(Gamma(x,t),t)*u(x,t)^2*Gamma(x,t)^4*epsilon^eta_order*eta-14/d*
epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^
(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d)
)*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(
epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d
))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(
epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),x)*diff(u(
x,t),x)*u(x,t)*Gamma(x,t)^4*epsilon^eta_order*eta+4/d*epsilon/(epsilon^(q*d))/(
epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*
abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^
2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/
4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),t)*diff(u(x,t),t)*u(x,t)*
Gamma(x,t)^4*epsilon^eta_order*eta-16/d*epsilon/(epsilon^(q*d))/(epsilon^q)*
epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(
epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon
^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2
*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*
abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-\
1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*
sigma_Q_order))^2*diff(Gamma(x,t),x)*diff(Gamma(x,t),t)*u(x,t)*Gamma(x,t)^3*
epsilon^eta_order*eta+epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(
diff(u(x,t),t),x)*u(x,t)^2*Gamma(x,t)^3*epsilon^eta_order*eta-8*epsilon/(
epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/
(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon
^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q)
)^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(
1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),t)^2*u(x,t)^2*Gamma(x,t)^3*
epsilon^eta_order*eta+4*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(
Gamma(x,t),t)^2*u(x,t)^2*Gamma(x,t)*epsilon^eta_order*eta-2*epsilon/(epsilon^(q
*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(
1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^
2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/
4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),x)^2*u(x,t)^2*Gamma(x,t)*
epsilon^zeta_order*zeta-8*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(
Gamma(x,t),x)^2*u(x,t)^4*Gamma(x,t)^3*epsilon^eta_order*eta-6*epsilon/(epsilon^
(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon
^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^
2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/
4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(x,t),x)^2*u(x,t)^2*Gamma(x,t)^5*
epsilon^eta_order*eta+8*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(
Gamma(x,t),x)^2*u(x,t)^2*Gamma(x,t)^3*epsilon^eta_order*eta-6*epsilon/(epsilon^
(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon
^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^
2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/
4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),x)^2*u(x,t)^2*Gamma(x,t)*
epsilon^eta_order*eta-epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(
diff(u(x,t),x),x)*u(x,t)*Gamma(x,t)^3*epsilon^zeta_order*zeta-2*epsilon/(
epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/
(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon
^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q)
)^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(
1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(Gamma(x,t),t),x)*u(x,t)*Gamma(x,t)^
2*epsilon^zeta_order*zeta+2*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(
diff(Gamma(x,t),x),x)*u(x,t)^2*Gamma(x,t)^4*epsilon^eta_order*eta+epsilon/(
epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/
(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon
^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q)
)^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(
1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(Gamma(x,t),t),x)*u(x,t)^3*Gamma(x,t
)^2*epsilon^eta_order*eta-2*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(
diff(u(x,t),x),x)*u(x,t)^3*Gamma(x,t)^5*epsilon^eta_order*eta-4*epsilon/(
epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/
(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon
^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q)
)^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(
1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(Gamma(x,t),t),x)*u(x,t)^3*Gamma(x,t
)^4*epsilon^eta_order*eta-4*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(
diff(u(x,t),t),x)*u(x,t)^2*Gamma(x,t)^5*epsilon^eta_order*eta+4*epsilon/(
epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/
(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon
^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q)
)^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(
1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(Gamma(x,t),t),x)*u(x,t)*Gamma(x,t)^
4*epsilon^eta_order*eta-2*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(
diff(u(x,t),t),t)*u(x,t)*Gamma(x,t)^5*epsilon^eta_order*eta+2*epsilon/(epsilon^
(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon
^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^
2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/
4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(Gamma(x,t),t),t)*u(x,t)^2*Gamma(x,t
)^2*epsilon^eta_order*eta+2*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(
diff(u(x,t),t),t)*u(x,t)*Gamma(x,t)^3*epsilon^eta_order*eta+2*epsilon/(epsilon^
(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon
^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^
2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/
4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),x)*diff(u(x,t),t)*Gamma(x,t)^
4*epsilon^eta_order*eta-3*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(
x,t),x)*diff(Gamma(x,t),t)*Gamma(x,t)^2*epsilon^eta_order*eta-4*epsilon/(
epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/
(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon
^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q)
)^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(
1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(x,t),x)*diff(Gamma(x,t),t)*Gamma(x,t)^
2*epsilon^zeta_order*zeta-3*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(
diff(Gamma(x,t),x),x)*u(x,t)^2*Gamma(x,t)^2*epsilon^eta_order*eta-2/d*epsilon/(
epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/
(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon
^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q)
)^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(
1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),x)*diff(u(x,t),t)*epsilon^
eta_order*eta-epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m
*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon
^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q
*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^
(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m
)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2
*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(Gamma(x,t),x),x
)*u(x,t)^2*Gamma(x,t)^2*epsilon^zeta_order*zeta-2*epsilon/(epsilon^(q*d))/(
epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*
abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^
2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/
4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(u(x,t),x),x)*u(x,t)*Gamma(x,t)^3*
epsilon^eta_order*eta-5*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(
diff(Gamma(x,t),t),x)*u(x,t)*Gamma(x,t)^2*epsilon^eta_order*eta-2*epsilon/(
epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/
(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon
^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q)
)^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(
1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(Gamma(x,t),x),x)*u(x,t)^4*Gamma(x,t
)^4*epsilon^eta_order*eta-2/d*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)
/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*
abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^
sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*
(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs
(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2
*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order)
)^2*diff(diff(Gamma(x,t),t),t)*Gamma(x,t)^4*epsilon^eta_order*eta+4/d*epsilon/(
epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/
(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon
^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q)
)^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(
1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(u(x,t),t),x)*Gamma(x,t)^3*epsilon^
eta_order*eta+4/d*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1
/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(
epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon
^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(
epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1
/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(
epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(
Gamma(x,t),t),t)*Gamma(x,t)^2*epsilon^eta_order*eta-8/d*epsilon/(epsilon^(q*d))
/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*
abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^
2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/
4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),t)^2*Gamma(x,t)^3*epsilon^
eta_order*eta-2*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2
*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(
epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon
^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(
epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1
/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(
epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(
Gamma(x,t),t),t)*u(x,t)^2*Gamma(x,t)^4*epsilon^eta_order*eta+2*epsilon/(epsilon
^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(
epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^
(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))
^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1
/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(x,t),x)*diff(Gamma(x,t),t)*Gamma(x,t)^
4*epsilon^eta_order*eta-epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(
Gamma(x,t),x)*diff(u(x,t),t)*Gamma(x,t)^2*epsilon^zeta_order*zeta-5*epsilon/(
epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/
(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon
^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q)
)^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(
1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),x)*diff(u(x,t),t)*Gamma(x,t)^
2*epsilon^eta_order*eta-2/d*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(
x,t),x)^2*Gamma(x,t)^5*epsilon^eta_order*eta+4/d*epsilon/(epsilon^(q*d))/(
epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*
abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^
2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/
4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(x,t),x)^2*Gamma(x,t)^3*epsilon^
eta_order*eta+2/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(
epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d
))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*epsilon^(1/2*p)*(epsilon^(1/4*m
*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*
(epsilon^(1/2*eta_order*d))^2*epsilon^(-1/2*eta_order)*(epsilon^(-1/2*
sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),x)*epsilon
^(-1/2*p)*epsilon^(1/2*eta_order)*e(x,t)*u(x,t)*Gamma(x,t)+2/(epsilon^(q*d))/(
epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*
abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^
2*(epsilon^(-1/2*p*d))^2*epsilon^(1/2*p)*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m)
)^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order
*d))^2*epsilon^(-1/2*eta_order)*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1
/2*sigma_Q_order))^2*diff(Gamma(x,t),x)*epsilon^(-1/2*p)*epsilon^(1/2*eta_order
)*P(x,t)*u(x,t)*Gamma(x,t)-2/d*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d
)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*
abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^
sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*
(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs
(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2
*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order)
)^2*diff(u(x,t),x)*diff(Gamma(x,t),t)*epsilon^eta_order*eta-2/d*epsilon/(
epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/
(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon
^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q)
)^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(
1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(Gamma(x,t),t),x)*u(x,t)*epsilon^
eta_order*eta-2/d*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1
/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(
epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon
^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(
epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1
/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(
epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(u(
x,t),t),x)*Gamma(x,t)*epsilon^eta_order*eta-2/d*epsilon/(epsilon^(q*d))/(
epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*
abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^
2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/
4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(u(x,t),t),x)*Gamma(x,t)^5*epsilon^
eta_order*eta+8/d*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1
/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(
epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon
^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(
epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1
/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(
epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x
,t),t)^2*Gamma(x,t)*epsilon^eta_order*eta = -1/ee*epsilon/(epsilon^(q*d))/(
epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*abs(m)*d))/(epsilon^
(eta_order*d))*epsilon^(sigma_Q_order*d)*(epsilon^sigma_Q_order)^2*(epsilon^(1/
2*q*d))^2*(epsilon^(1/2*q))^4*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(
epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1
/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(
epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^4*(epsilon^(-1
/2*p))^2*(epsilon^(1/2*eta_order))^2*diff(phi(x,t),x)*temp(x,t)*diff(
chempot_on_temp(x,t),x)*u(x,t)^2*Gamma(x,t)^2*sigma_Q-1/ee*epsilon/(epsilon^(q*
d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*abs(m)*d))/(
epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*(epsilon^sigma_Q_order)^2*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^4*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^4*(
epsilon^(-1/2*p))^2*(epsilon^(1/2*eta_order))^2*diff(phi(x,t),x)*sigma_Q*Gamma(
x,t)^2*u(x,t)*temp(x,t)*diff(chempot_on_temp(x,t),t)+ee/(epsilon^(q*d))/(
epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*
abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^
2*(epsilon^(-1/2*p*d))^2*epsilon^(1/2*p)*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m)
)^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order
*d))^2*epsilon^(-1/2*eta_order)*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1
/2*sigma_Q_order))^2*epsilon^(-1/2*p)*epsilon^(1/2*eta_order)*diff(phi(x,t),x)*
n(x,t)*Gamma(x,t)*u(x,t)+epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*(epsilon^sigma_Q_order)
^2*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^4*(epsilon^(-1/2*p*d))^2*(epsilon^(1
/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^4*(
epsilon^(-1/2*p))^2*(epsilon^(1/2*eta_order))^2*diff(phi(x,t),x)^2*sigma_Q*
Gamma(x,t)-1/ee*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2
*m*d))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*
d)*(epsilon^sigma_Q_order)^2*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^4*(epsilon
^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(
epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^
2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/
2*sigma_Q_order))^4*(epsilon^(-1/2*p))^2*(epsilon^(1/2*eta_order))^2*diff(phi(x
,t),x)*sigma_Q*temp(x,t)*diff(chempot_on_temp(x,t),x), 2*epsilon/(epsilon^(q*d)
)/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2
*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^
2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/
4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),x)*diff(u(x,t),x)*u(x,t)^2*
Gamma(x,t)^4*epsilon^eta_order*eta-2/d*epsilon/(epsilon^(q*d))/(epsilon^q)*
epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(
epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon
^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2
*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*
abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-\
1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*
sigma_Q_order))^2*diff(u(x,t),t)*Gamma(x,t)^5*diff(u(x,t),x)*epsilon^eta_order*
eta-2/d*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(
epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d
))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1
/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m))
)^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(x,t),t)*Gamma(x,t)^
4*diff(Gamma(x,t),t)*epsilon^eta_order*eta+4/d*epsilon/(epsilon^(q*d))/(epsilon
^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d)
)/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*
epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*
p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^
(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(
epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*
sigma_Q_order))^2*diff(u(x,t),t)*Gamma(x,t)^3*diff(u(x,t),x)*epsilon^eta_order*
eta+4/d*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(
epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d
))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1
/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m))
)^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(x,t),t)*Gamma(x,t)^
2*diff(Gamma(x,t),t)*epsilon^eta_order*eta-2*epsilon/(epsilon^(q*d))/(epsilon^q
)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/
(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*
epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*
p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^
(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(
epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*
sigma_Q_order))^2*diff(Gamma(x,t),t)*diff(u(x,t),t)*u(x,t)^2*Gamma(x,t)^4*
epsilon^eta_order*eta+2/d*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*u
(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon
^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^
2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*
eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))
^2*diff(Gamma(x,t),x)*diff(u(x,t),t)*epsilon^eta_order*eta+2/d*epsilon/(epsilon
^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(
epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^
(sigma_Q_order*d)*epsilon^sigma_Q_order*u(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(
1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(
epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon
^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order
*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(x,t),x)*diff(Gamma(x,t),t)*
epsilon^eta_order*eta+2/d*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*u
(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon
^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^
2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*
eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))
^2*diff(diff(u(x,t),t),x)*Gamma(x,t)*epsilon^eta_order*eta-2/d*epsilon/(epsilon
^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(
epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^
(sigma_Q_order*d)*epsilon^sigma_Q_order*u(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(
1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(
epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon
^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order
*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(x,t),x)^2*Gamma(x,t)^5*epsilon^
eta_order*eta+4/d*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1
/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(
epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*u(x,t)*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(
x,t),x)^2*Gamma(x,t)^3*epsilon^eta_order*eta+2/d*epsilon/(epsilon^(q*d))/(
epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*
abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^
2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/
4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(x,t),x)^2*u(x,t)^3*Gamma(x,t)^5*
epsilon^eta_order*eta-4*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(
x,t),x)*diff(u(x,t),t)*u(x,t)^2*Gamma(x,t)^5*epsilon^eta_order*eta+2*epsilon/(
epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/
(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon
^(sigma_Q_order*d)*epsilon^sigma_Q_order*u(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^
(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(
epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon
^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order
*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(x,t),x)*diff(Gamma(x,t),t)*Gamma
(x,t)^4*epsilon^eta_order*eta-7*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*
d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2
*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^
sigma_Q_order*u(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p
*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(
1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(
epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*
sigma_Q_order))^2*diff(Gamma(x,t),x)*diff(u(x,t),t)*Gamma(x,t)^2*epsilon^
eta_order*eta-2*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2
*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(
epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon
^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(
epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1
/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(
epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x
,t),x)*diff(Gamma(x,t),t)*u(x,t)^4*Gamma(x,t)*epsilon^eta_order*eta-3*epsilon/(
epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/
(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon
^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q)
)^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(
1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),x)*diff(u(x,t),t)*u(x,t)^3*
Gamma(x,t)^2*epsilon^eta_order*eta-3*epsilon/(epsilon^(q*d))/(epsilon^q)*
epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(
epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon
^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2
*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*
abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-\
1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*
sigma_Q_order))^2*diff(u(x,t),x)*diff(Gamma(x,t),t)*u(x,t)^3*Gamma(x,t)^2*
epsilon^eta_order*eta-2*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(
x,t),x)*diff(u(x,t),t)*u(x,t)^2*Gamma(x,t)^3*epsilon^eta_order*eta+2*epsilon/(
epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/
(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon
^(sigma_Q_order*d)*epsilon^sigma_Q_order*u(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^
(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(
epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon
^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order
*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),x)*diff(u(x,t),t)*Gamma
(x,t)^4*epsilon^eta_order*eta-epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)
/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*
abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^
sigma_Q_order*u(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p
*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(
1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(
epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*
sigma_Q_order))^2*diff(Gamma(x,t),x)*diff(u(x,t),t)*Gamma(x,t)^2*epsilon^
zeta_order*zeta-2*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1
/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(
epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon
^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(
epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1
/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(
epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x
,t),x)*diff(u(x,t),x)*u(x,t)^4*Gamma(x,t)^4*epsilon^eta_order*eta-2*epsilon/(
epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/
(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon
^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q)
)^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(
1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),x)*diff(u(x,t),t)*u(x,t)^3*
Gamma(x,t)^4*epsilon^eta_order*eta-12*epsilon/(epsilon^(q*d))/(epsilon^q)*
epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(
epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon
^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2
*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*
abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-\
1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*
sigma_Q_order))^2*diff(Gamma(x,t),x)*diff(u(x,t),x)*u(x,t)^2*Gamma(x,t)^2*
epsilon^eta_order*eta-4*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(
Gamma(x,t),t)*diff(u(x,t),t)*u(x,t)^2*Gamma(x,t)^2*epsilon^eta_order*eta-2*
epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^
(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d)
)*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(
epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d
))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(
epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(x,t),x)*diff(Gamma(
x,t),t)*u(x,t)^3*Gamma(x,t)^4*epsilon^eta_order*eta-epsilon/(epsilon^(q*d))/(
epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*
abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*u(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(1
/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(
epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon
^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order
*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(x,t),x)*diff(Gamma(x,t),t)*Gamma
(x,t)^2*epsilon^zeta_order*zeta-7*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(
p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1
/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^
sigma_Q_order*u(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p
*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(
1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(
epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*
sigma_Q_order))^2*diff(u(x,t),x)*diff(Gamma(x,t),t)*Gamma(x,t)^2*epsilon^
eta_order*eta-epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m
*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon
^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q
*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^
(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m
)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2
*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),x)*diff(u
(x,t),x)*u(x,t)^2*Gamma(x,t)^2*epsilon^zeta_order*zeta+1/(epsilon^(q*d))/(
epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*
abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*Gamma(x,t)^2*(epsilon^(1/2*q*d))^2*(
epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*epsilon^(1/2*p)*(epsilon^(1/4*m*d))^2
*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(
epsilon^(1/2*eta_order*d))^2*epsilon^(-1/2*eta_order)*(epsilon^(-1/2*
sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(x,t),t)*epsilon^(-1
/2*p)*epsilon^(1/2*eta_order)*e(x,t)+1/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d
)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*
abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^
sigma_Q_order*Gamma(x,t)^2*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(
-1/2*p*d))^2*epsilon^(1/2*p)*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon
^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*
epsilon^(-1/2*eta_order)*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*
sigma_Q_order))^2*diff(u(x,t),t)*epsilon^(-1/2*p)*epsilon^(1/2*eta_order)*P(x,t
)+2/d*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(
epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d
))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1
/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m))
)^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(Gamma(x,t),t),x)
*epsilon^eta_order*eta-epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*u
(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon
^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^
2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*
eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))
^2*diff(diff(Gamma(x,t),t),t)*epsilon^zeta_order*zeta-epsilon/(epsilon^(q*d))/(
epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*
abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*u(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(1
/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(
epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon
^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order
*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(Gamma(x,t),x),x)*epsilon^
eta_order*eta-2*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2
*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(
epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon
^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(
epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1
/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(
epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(u(
x,t),x),x)*Gamma(x,t)*epsilon^eta_order*eta-epsilon/(epsilon^(q*d))/(epsilon^q)
*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(
epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon
^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2
*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*
abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-\
1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*
sigma_Q_order))^2*diff(diff(Gamma(x,t),x),x)*u(x,t)*epsilon^zeta_order*zeta+2*
epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^
(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d)
)*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(
epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d
))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(
epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(x,t),t)*diff(Gamma(
x,t),t)*epsilon^eta_order*eta-4*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*
d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2
*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^
sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*
(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs
(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2
*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order)
)^2*diff(Gamma(x,t),x)*diff(u(x,t),x)*epsilon^eta_order*eta-2*epsilon/(epsilon^
(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon
^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^
2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/
4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),x)*diff(u(x,t),x)*epsilon^
zeta_order*zeta-epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2
*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(
epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon
^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(
epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1
/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(
epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(u(
x,t),x),x)*Gamma(x,t)*epsilon^zeta_order*zeta-epsilon/(epsilon^(q*d))/(epsilon^
q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))
/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*
epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*
p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^
(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(
epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*
sigma_Q_order))^2*diff(diff(u(x,t),t),t)*Gamma(x,t)^3*epsilon^eta_order*eta+
epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^
(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d)
)*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(
epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d
))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(
epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(Gamma(x,t),t),x)
*Gamma(x,t)^2*epsilon^eta_order*eta+epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon
^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^
(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^
sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*
(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs
(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2
*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order)
)^2*diff(diff(u(x,t),t),t)*Gamma(x,t)*epsilon^eta_order*eta-epsilon/(epsilon^(q
*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(
1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^
2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/
4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(Gamma(x,t),t),x)*u(x,t)^2*epsilon^
eta_order*eta-epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m
*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon
^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q
*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^
(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m
)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2
*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(Gamma(x,t),t),x
)*u(x,t)^2*epsilon^zeta_order*zeta-epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^
(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(
1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^
sigma_Q_order*u(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p
*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(
1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(
epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*
sigma_Q_order))^2*diff(diff(Gamma(x,t),t),t)*epsilon^eta_order*eta-epsilon/(
epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/
(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon
^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q)
)^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(
1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(Gamma(x,t),t),x)*epsilon^eta_order*
eta+1/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1
/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*
epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*u(x,t)*(epsilon^(1/2*q*d))^2*(
epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*epsilon^(1/2*p)*(epsilon^(1/4*m*d))^2
*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(
epsilon^(1/2*eta_order*d))^2*epsilon^(-1/2*eta_order)*(epsilon^(-1/2*
sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*epsilon^(-1/2*p)*epsilon^(
1/2*eta_order)*diff(P(x,t),t)-epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)
/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*
abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^
sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*
(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs
(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2
*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order)
)^2*diff(diff(Gamma(x,t),t),x)*epsilon^zeta_order*zeta+1/(epsilon^(q*d))/(
epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*
abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^
2*(epsilon^(-1/2*p*d))^2*epsilon^(1/2*p)*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m)
)^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order
*d))^2*epsilon^(-1/2*eta_order)*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1
/2*sigma_Q_order))^2*epsilon^(-1/2*p)*epsilon^(1/2*eta_order)*diff(P(x,t),x)-2/
d*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(
epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*u(x,t)*(epsilon^(
1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(
epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1
/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(
epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x
,t),x)*diff(u(x,t),t)*Gamma(x,t)^4*epsilon^eta_order*eta-2/d*epsilon/(epsilon^(
q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^
(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*u(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(1
/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(
epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon
^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order
*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(x,t),x)*diff(Gamma(x,t),t)*Gamma
(x,t)^4*epsilon^eta_order*eta-2/d*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(
p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1
/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^
sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*
(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs
(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2
*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order)
)^2*diff(Gamma(x,t),x)*diff(u(x,t),x)*u(x,t)^2*Gamma(x,t)^4*epsilon^eta_order*
eta+4/d*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(
epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d
))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1
/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m))
)^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),x)*diff(u(
x,t),x)*u(x,t)^2*Gamma(x,t)^2*epsilon^eta_order*eta+2/d*epsilon/(epsilon^(q*d))
/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*
abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^
2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/
4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),x)*diff(u(x,t),t)*u(x,t)^3*
Gamma(x,t)^4*epsilon^eta_order*eta+2/d*epsilon/(epsilon^(q*d))/(epsilon^q)*
epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(
epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon
^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2
*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*
abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-\
1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*
sigma_Q_order))^2*diff(Gamma(x,t),x)*diff(u(x,t),x)*u(x,t)^4*Gamma(x,t)^4*
epsilon^eta_order*eta+2/d*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(
x,t),x)*diff(Gamma(x,t),t)*u(x,t)^3*Gamma(x,t)^4*epsilon^eta_order*eta+4/d*
epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^
(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d)
)*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*u(x,t)*(epsilon^(1/2*q*d))^2*
(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*
d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(
epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),x)*diff(u(
x,t),t)*Gamma(x,t)^2*epsilon^eta_order*eta+2/d*epsilon/(epsilon^(q*d))/(epsilon
^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d)
)/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*
epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*
p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^
(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(
epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*
sigma_Q_order))^2*diff(Gamma(x,t),t)*diff(u(x,t),t)*u(x,t)^2*Gamma(x,t)^4*
epsilon^eta_order*eta+4/d*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*u
(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon
^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^
2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*
eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))
^2*diff(u(x,t),x)*diff(Gamma(x,t),t)*Gamma(x,t)^2*epsilon^eta_order*eta+2/d*
epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^
(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d)
)*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(
epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d
))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(
epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(x,t),x)*diff(u(x,t)
,t)*u(x,t)^2*Gamma(x,t)^5*epsilon^eta_order*eta+2*epsilon/(epsilon^(q*d))/(
epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*
abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*u(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(1
/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(
epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon
^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order
*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),t)^2*Gamma(x,t)*epsilon
^eta_order*eta-6*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/
2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(
epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*u(x,t)*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(
x,t),x)^2*Gamma(x,t)^3*epsilon^eta_order*eta-2*epsilon/(epsilon^(q*d))/(epsilon
^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d)
)/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*
epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*
p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^
(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(
epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*
sigma_Q_order))^2*diff(diff(u(x,t),x),x)*u(x,t)^2*Gamma(x,t)^3*epsilon^
eta_order*eta-4*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2
*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(
epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon
^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(
epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1
/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(
epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(x,t),
t)*Gamma(x,t)^3*diff(u(x,t),x)*epsilon^eta_order*eta-2*epsilon/(epsilon^(q*d))/
(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*
abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^
2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/
4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),t)^2*u(x,t)^3*Gamma(x,t)*
epsilon^eta_order*eta-2*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(
x,t),x)^2*u(x,t)^3*Gamma(x,t)^5*epsilon^eta_order*eta-2*epsilon/(epsilon^(q*d))
/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*
abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^
2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/
4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),x)^2*u(x,t)^3*Gamma(x,t)*
epsilon^eta_order*eta+2*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*u
(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon
^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^
2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*
eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))
^2*diff(Gamma(x,t),x)^2*Gamma(x,t)*epsilon^eta_order*eta-epsilon/(epsilon^(q*d)
)/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2
*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*u(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(1
/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(
epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon
^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order
*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(x,t),x)^2*Gamma(x,t)^3*epsilon^
zeta_order*zeta-epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2
*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(
epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*u(x,t)*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(
diff(u(x,t),t),x)*Gamma(x,t)*epsilon^eta_order*eta-2*epsilon/(epsilon^(q*d))/(
epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*
abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*u(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(1
/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(
epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon
^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order
*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(x,t),t)^2*Gamma(x,t)^5*epsilon^
eta_order*eta-epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m
*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon
^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q
*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^
(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m
)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2
*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(Gamma(x,t),t),t
)*u(x,t)^3*Gamma(x,t)^2*epsilon^eta_order*eta-epsilon/(epsilon^(q*d))/(epsilon^
q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))
/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*
epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*
p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^
(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(
epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*
sigma_Q_order))^2*diff(diff(u(x,t),t),t)*u(x,t)^2*Gamma(x,t)^3*epsilon^
eta_order*eta+epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m
*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon
^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*u(x,t)*(epsilon
^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(
epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1
/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(
epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(
Gamma(x,t),t),t)*Gamma(x,t)^2*epsilon^eta_order*eta-epsilon/(epsilon^(q*d))/(
epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*
abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*u(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(1
/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(
epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon
^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order
*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(u(x,t),t),x)*Gamma(x,t)*
epsilon^zeta_order*zeta-epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(
diff(Gamma(x,t),t),x)*u(x,t)^4*Gamma(x,t)^2*epsilon^eta_order*eta-epsilon/(
epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/
(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon
^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q)
)^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(
1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(u(x,t),t),x)*u(x,t)^3*Gamma(x,t)^3*
epsilon^eta_order*eta-epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(
diff(Gamma(x,t),x),x)*u(x,t)^3*Gamma(x,t)^2*epsilon^eta_order*eta-6*epsilon/(
epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/
(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon
^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q)
)^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(
1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(x,t),t)*Gamma(x,t)^2*diff(Gamma(x,t),t
)*epsilon^eta_order*eta+2*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*
Gamma(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(
epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(
m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*
eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))
^2*diff(Gamma(x,t),x)*diff(Gamma(x,t),t)*epsilon^eta_order*eta-epsilon/(epsilon
^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(
epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^
(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))
^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1
/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(x,t),t)*Gamma(x,t)^3*diff(u(x,t),x)*
epsilon^zeta_order*zeta-epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(
epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p
))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order)
)^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(
x,t),t)*Gamma(x,t)^2*diff(Gamma(x,t),t)*epsilon^zeta_order*zeta-epsilon/(
epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/
(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon
^(sigma_Q_order*d)*epsilon^sigma_Q_order*u(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^
(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(
epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon
^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order
*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),x)*diff(u(x,t),t)*
epsilon^eta_order*eta-epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*u
(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon
^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^
2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*
eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))
^2*diff(u(x,t),x)*diff(Gamma(x,t),t)*epsilon^eta_order*eta-3*epsilon/(epsilon^(
q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^
(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*u(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(1
/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(
epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon
^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order
*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(u(x,t),t),x)*Gamma(x,t)^3*
epsilon^eta_order*eta+epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs
(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*u
(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon
^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^
2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*
eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))
^2*diff(diff(Gamma(x,t),x),x)*Gamma(x,t)^2*epsilon^eta_order*eta-epsilon/(
epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/
(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon
^(sigma_Q_order*d)*epsilon^sigma_Q_order*u(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^
(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(
epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon
^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order
*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),x)*diff(u(x,t),t)*
epsilon^zeta_order*zeta+1/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1
/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(
epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*Gamma(x,
t)^2*u(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*
epsilon^(1/2*p)*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*
d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*epsilon^(-1/2*
eta_order)*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*
diff(u(x,t),x)*epsilon^(-1/2*p)*epsilon^(1/2*eta_order)*e(x,t)+1/(epsilon^(q*d)
)/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2
*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*Gamma(x,t)^2*u(x,t)*(epsilon^(1/2*q*d))^
2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*epsilon^(1/2*p)*(epsilon^(1/4*m*d)
)^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(
epsilon^(1/2*eta_order*d))^2*epsilon^(-1/2*eta_order)*(epsilon^(-1/2*
sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(u(x,t),x)*epsilon^(-1
/2*p)*epsilon^(1/2*eta_order)*P(x,t)-epsilon/(epsilon^(q*d))/(epsilon^q)*
epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(
epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon
^sigma_Q_order*u(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*
p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^
(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(
epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*
sigma_Q_order))^2*diff(u(x,t),x)*diff(Gamma(x,t),t)*epsilon^zeta_order*zeta+2*
epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^
(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d)
)*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*Gamma(x,t)^2*(epsilon^(1/2*q*
d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(
1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)
))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),x)*diff(u(
x,t),x)*epsilon^eta_order*eta+2*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*
d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2
*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^
sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*
(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs
(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2
*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order)
)^2*diff(u(x,t),t)*Gamma(x,t)^4*diff(Gamma(x,t),t)*epsilon^eta_order*eta+2/d*
epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^
(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d)
)*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(
epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d
))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(
epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(Gamma(x,t),t),x)
*u(x,t)^2*epsilon^eta_order*eta+2/d*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon
^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^
(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^
sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*
(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs
(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2
*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order)
)^2*diff(diff(Gamma(x,t),x),x)*u(x,t)*epsilon^eta_order*eta+4/d*epsilon/(
epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/
(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon
^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q)
)^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(
1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^2*diff(Gamma(x,t),x)*diff(u(x,t),x)*epsilon^
eta_order*eta+2/d*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1
/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(
epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon
^(1/2*q*d))^2*(epsilon^(1/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(
epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1
/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(
epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(u(
x,t),x),x)*Gamma(x,t)*epsilon^eta_order*eta+2/d*epsilon/(epsilon^(q*d))/(
epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*
abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*u(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(1
/2*q))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(
epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon
^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order
*d))^2*(epsilon^(-1/2*sigma_Q_order))^2*diff(diff(Gamma(x,t),t),t)*epsilon^
eta_order*eta = -1/ee*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*(epsilon^sigma_Q_order)^2*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*
q))^4*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon
^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^4*(epsilon^(-1/2*p))^2*(epsilon^(1/2*eta_order)
)^2*diff(phi(x,t),x)*sigma_Q*Gamma(x,t)^2*u(x,t)*temp(x,t)*diff(chempot_on_temp
(x,t),x)-1/ee*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m
*d))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)
*(epsilon^sigma_Q_order)^2*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^4*(epsilon^(
-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(
epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^
2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/
2*sigma_Q_order))^4*(epsilon^(-1/2*p))^2*(epsilon^(1/2*eta_order))^2*diff(phi(x
,t),x)*temp(x,t)*diff(chempot_on_temp(x,t),t)*Gamma(x,t)^2*sigma_Q+ee/(epsilon^
(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon
^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^
2*(epsilon^(-1/2*p*d))^2*epsilon^(1/2*p)*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m)
)^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order
*d))^2*epsilon^(-1/2*eta_order)*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1
/2*sigma_Q_order))^2*epsilon^(-1/2*p)*epsilon^(1/2*eta_order)*diff(phi(x,t),x)*
n(x,t)*Gamma(x,t)+1/ee*epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*(epsilon^sigma_Q_order)^2*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*
q))^4*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon
^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2
*(epsilon^(-1/2*sigma_Q_order))^4*(epsilon^(-1/2*p))^2*(epsilon^(1/2*eta_order)
)^2*diff(phi(x,t),x)*sigma_Q*temp(x,t)*diff(chempot_on_temp(x,t),t)+1/ee*
epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^
(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*(epsilon^
sigma_Q_order)^2*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^4*(epsilon^(-1/2*p*d))
^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*
abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-\
1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*
sigma_Q_order))^4*(epsilon^(-1/2*p))^2*(epsilon^(1/2*eta_order))^2*diff(phi(x,t
),x)*temp(x,t)*diff(chempot_on_temp(x,t),x)*u(x,t)^3*Gamma(x,t)^2*sigma_Q+1/ee*
epsilon/(epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^
(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*(epsilon^
sigma_Q_order)^2*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q))^4*(epsilon^(-1/2*p*d))
^2*(epsilon^(1/2*p))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*
abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-\
1/2*eta_order))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*(epsilon^(-1/2*
sigma_Q_order))^4*(epsilon^(-1/2*p))^2*(epsilon^(1/2*eta_order))^2*diff(phi(x,t
),x)*sigma_Q*Gamma(x,t)^2*u(x,t)^2*temp(x,t)*diff(chempot_on_temp(x,t),t)-ee/(
epsilon^(q*d))/(epsilon^q)*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/
(epsilon^(1/2*abs(m)*d))/(epsilon^(1/2*abs(m)))/(epsilon^(eta_order*d))*epsilon
^(sigma_Q_order*d)*epsilon^sigma_Q_order*(epsilon^(1/2*q*d))^2*(epsilon^(1/2*q)
)^2*(epsilon^(-1/2*p*d))^2*epsilon^(1/2*p)*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*
m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*epsilon^(-1/2*eta_order)*(epsilon^(-1/2*sigma_Q_order*d))^2*(
epsilon^(-1/2*sigma_Q_order))^2*epsilon^(-1/2*p)*epsilon^(1/2*eta_order)*diff(
phi(x,t),x)*n(x,t)*Gamma(x,t)*u(x,t)^2+1/ee*epsilon/(epsilon^(q*d))/(epsilon^q)
*epsilon^(p*d)/(epsilon^(1/2*m*d))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order
*d))*epsilon^(sigma_Q_order*d)*(epsilon^sigma_Q_order)^2*u(x,t)*(epsilon^(1/2*q
*d))^2*(epsilon^(1/2*q))^4*(epsilon^(-1/2*p*d))^2*(epsilon^(1/2*p))^2*(epsilon^
(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m
)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*eta_order))^2*(epsilon^(-1/2
*sigma_Q_order*d))^2*(epsilon^(-1/2*sigma_Q_order))^4*(epsilon^(-1/2*p))^2*(
epsilon^(1/2*eta_order))^2*diff(phi(x,t),x)*sigma_Q*temp(x,t)*diff(
chempot_on_temp(x,t),x), epsilon*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(
epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*epsilon^(1/
4*abs(m))*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*
epsilon^(-1/4*abs(m))*diff(s(x,t),x)/(epsilon^(q*d))*epsilon^(p*d)/(epsilon^(1/
2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*
epsilon^(sigma_Q_order*d) = 8*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^
(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m
)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+
zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(
epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)/d*(epsilon^(1/2*q*d))
^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1
/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon
^(-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),x)*u(x,t)^3*epsilon^eta_order*eta*
Gamma(x,t)^4*diff(Gamma(x,t),t)+8*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*
epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1
/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,
q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(
epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2
*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4
*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(
-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),x)/d*epsilon^eta_order*eta*Gamma(x,t)^
2*diff(Gamma(x,t),t)*u(x,t)+4*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^
(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m
)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+
zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(
epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2
*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4
*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(
-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),x)/d*epsilon^eta_order*eta*Gamma(x,t)^
3*u(x,t)*diff(u(x,t),x)-2*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d
)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d)
)/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+
zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(
epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2
*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4
*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(
-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),x)/d*epsilon^eta_order*eta*Gamma(x,t)^
5*u(x,t)*diff(u(x,t),x)-4*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d
)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d)
)/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+
zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(
epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)/d*(epsilon^(1/2*q*d))
^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1
/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon
^(-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),x)*u(x,t)^5*epsilon^eta_order*eta*
Gamma(x,t)^5*diff(u(x,t),x)-8*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^
(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m
)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+
zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(
epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)/d*(epsilon^(1/2*q*d))
^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1
/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon
^(-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),x)*u(x,t)^3*epsilon^eta_order*eta*
Gamma(x,t)^3*diff(u(x,t),x)-4*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^
(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m
)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+
zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(
epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)/d*(epsilon^(1/2*q*d))
^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1
/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon
^(-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),x)*u(x,t)^5*epsilon^eta_order*eta*
diff(Gamma(x,t),t)*Gamma(x,t)^4-8*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*
epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1
/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,
q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(
epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)/d*(epsilon^(1/2*q*d))
^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1
/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon
^(-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),x)*u(x,t)^3*epsilon^eta_order*eta*
diff(Gamma(x,t),t)*Gamma(x,t)^2+6*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*
epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1
/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,
q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(
epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)/d*(epsilon^(1/2*q*d))
^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1
/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon
^(-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),x)*u(x,t)^3*epsilon^eta_order*eta*
Gamma(x,t)^5*diff(u(x,t),x)-4*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^
(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m
)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+
zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(
epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)/d*Gamma(x,t)^4*(
epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4
*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(u(x,t),x)*epsilon^
eta_order*eta*u(x,t)*diff(u(x,t),t)-4*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*
epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1
/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,
q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(
epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)/d*(epsilon^(1/2*q*d))
^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1
/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon
^(-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),x)*u(x,t)^2*epsilon^eta_order*eta*
Gamma(x,t)^3*diff(u(x,t),t)-2*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^
(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m
)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+
zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(
epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)/d*Gamma(x,t)^6*(
epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4
*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(u(x,t),x)*epsilon^
eta_order*eta*u(x,t)^3*diff(u(x,t),t)-4*epsilon^(-1/2*eta_order)/(epsilon^(q*d)
)*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^
(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(
p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(
epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)/d*(epsilon^(1/2*q*d))
^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1
/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon
^(-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),x)*u(x,t)*epsilon^eta_order*eta*
Gamma(x,t)*diff(u(x,t),x)-2*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p
*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*
d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+
zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(
epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)/d*Gamma(x,t)^5*(
epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4
*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(u(x,t),t)*epsilon^
eta_order*eta*u(x,t)^3*diff(Gamma(x,t),t)-4*epsilon^(-1/2*eta_order)/(epsilon^(
q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(
epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(
epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon
^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)/d*Gamma(x
,t)^3*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(
epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon
^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(u(x,t),t)*epsilon
^eta_order*eta*diff(Gamma(x,t),t)*u(x,t)+2*epsilon^(-1/2*eta_order)/(epsilon^(q
*d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(
epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(
epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon
^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)/d*Gamma(x
,t)^6*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(
epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon
^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(u(x,t),t)*epsilon
^eta_order*eta*u(x,t)*diff(u(x,t),x)-4*epsilon^(-1/2*eta_order)/(epsilon^(q*d))
*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(
1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p
,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(
epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2
*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4
*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(
-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),x)/d*epsilon^eta_order*eta*Gamma(x,t)^
4*u(x,t)*diff(Gamma(x,t),t)+2*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^
(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m
)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+
zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(
epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)/d*Gamma(x,t)^5*(
epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4
*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(u(x,t),t)*epsilon^
eta_order*eta*u(x,t)*diff(Gamma(x,t),t)+epsilon^(-1/2*eta_order)/(epsilon^(q*d)
)*(epsilon^(1/2*q))^2*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))*epsilon
^(1/2*m)/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*(epsilon^(-1/2*sigma_Q_order))^2/(epsilon^min(p,q,p+zeta_order
-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))*epsilon^(-1/2*p)*epsilon^(1/2*abs(m)
)*epsilon^(1/2*eta_order)*temp(x,t)/ee^2*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p
*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*diff(chempot_on_temp(x,t),t)^2*Gamma(x,t)^2*epsilon^
sigma_Q_order*sigma_Q-epsilon^(-1/2*eta_order)/(epsilon^(q*d))*(epsilon^(1/2*q)
)^2*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(
epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*(
epsilon^(-1/2*sigma_Q_order))^2/(epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs
(m),q+1/2*m+1/2*abs(m)))*epsilon^(-1/2*p)/(epsilon^(1/2*abs(m)))*epsilon^(1/2*
eta_order)/temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4
*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^
2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(phi(x,t
),x)^2*Gamma(x,t)^2*u(x,t)^2*epsilon^sigma_Q_order*sigma_Q-4*epsilon^(-1/2*
eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(
epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2
*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/
temp(x,t)/d*Gamma(x,t)^5*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^
(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m
)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(u(x
,t),x)*epsilon^eta_order*eta*diff(Gamma(x,t),t)*u(x,t)^4-8*epsilon^(-1/2*
eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(
epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2
*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/
temp(x,t)/d*Gamma(x,t)^3*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^
(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m
)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(u(x
,t),x)*epsilon^eta_order*eta*diff(Gamma(x,t),t)*u(x,t)^2+6*epsilon^(-1/2*
eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(
epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2
*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/
temp(x,t)/d*Gamma(x,t)^5*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^
(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m
)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(u(x
,t),x)*epsilon^eta_order*eta*u(x,t)^2*diff(Gamma(x,t),t)-2*epsilon^(-1/2*
eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(
epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2
*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/
temp(x,t)/d*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*
(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(
epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t)
,x)*u(x,t)^4*epsilon^eta_order*eta*Gamma(x,t)^5*diff(u(x,t),t)+2*epsilon^(-1/2*
eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(
epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2
*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/
temp(x,t)/d*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*
(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(
epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t)
,x)*epsilon^eta_order*eta*Gamma(x,t)^5*u(x,t)^2*diff(u(x,t),t)+2*epsilon^(-1/2*
eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(
epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2
*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/
temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(
epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon
^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),x)^2*u
(x,t)^6*epsilon^eta_order*eta*Gamma(x,t)^4+2*epsilon^(-1/2*eta_order)/(epsilon^
(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(
epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(
epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon
^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*Gamma(x,t
)^6*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon
^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(u(x,t),x)^2*epsilon^
eta_order*eta*u(x,t)^4+4*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)
*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))
/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+
zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(
epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*Gamma(x,t)^4*(epsilon
^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*
(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))
^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(u(x,t),x)^2*epsilon^eta_order*eta*u(
x,t)^2-2*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)
/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order
,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(
epsilon^(1/2*eta_order))/temp(x,t)/d*Gamma(x,t)^2*(epsilon^(1/2*q*d))^2*(
epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*
abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-\
1/2*sigma_Q_order*d))^2*diff(u(x,t),x)^2*epsilon^eta_order*eta-2*epsilon^(-1/2*
eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(
epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2
*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/
temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(
epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon
^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),t)^2/d
*epsilon^eta_order*eta*Gamma(x,t)^4-2*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*
epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1
/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,
q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(
epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)/d*(epsilon^(1/2*q*d))
^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1
/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon
^(-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),x)^2*u(x,t)^2*epsilon^eta_order*eta+
2*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order
,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(
epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2
*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^
(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^
2*diff(Gamma(x,t),x)*u(x,t)*epsilon^eta_order*eta*diff(Gamma(x,t),t)+4*epsilon^
(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*
d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^
(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/
2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/
temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(
epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon
^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),x)^2*u
(x,t)^4*epsilon^eta_order*eta*Gamma(x,t)^2-4*epsilon^(-1/2*eta_order)/(epsilon^
(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(
epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(
epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon
^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^
(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(
epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^
2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),t)^2*u(x,t)^2*epsilon^
eta_order*eta*Gamma(x,t)^4+2*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(
p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)
*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+
zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(
epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2
*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4
*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(
-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),t)^2*u(x,t)^4*epsilon^eta_order*eta*
Gamma(x,t)^4+5*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(
1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^
(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-
eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(
m)))/(epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p
*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*diff(Gamma(x,t),t)^2*u(x,t)^2*epsilon^eta_order*eta*Gamma(x
,t)^2-2*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*(epsilon^(1/2*q))^2*epsilon^(p
*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*abs(m)*d))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)*(epsilon^(-1/2*sigma_Q_order))^2/(
epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))*epsilon^
(-1/2*p)*epsilon^(1/2*eta_order)/ee*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^
2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon
^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))
^2*diff(chempot_on_temp(x,t),x)*epsilon^sigma_Q_order*sigma_Q*diff(phi(x,t),x)*
Gamma(x,t)-4*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/
2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order
,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(
epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2
*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^
(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^
2*diff(Gamma(x,t),x)^2*u(x,t)^4*epsilon^eta_order*eta*Gamma(x,t)^4-epsilon^(-1/
2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/
(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2
*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/
temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(
epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon
^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),x)^2*
epsilon^zeta_order*zeta*Gamma(x,t)^2*u(x,t)^2-2*epsilon^(-1/2*eta_order)/(
epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*
m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/
(epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(
epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*(
epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4
*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),x)*epsilon^
eta_order*eta*Gamma(x,t)^3*diff(u(x,t),t)-epsilon^(-1/2*eta_order)/(epsilon^(q*
d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(
epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(
epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon
^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^
(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(
epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^
2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),t)*epsilon^zeta_order*zeta
*Gamma(x,t)^3*diff(u(x,t),x)+2*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon
^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(
m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+
zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(
epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2
*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4
*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(
-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),x)*epsilon^eta_order*eta*Gamma(x,t)*
diff(u(x,t),t)+2*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon
^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(
epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-
eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(
m)))/(epsilon^(1/2*eta_order))/temp(x,t)*Gamma(x,t)*(epsilon^(1/2*q*d))^2*(
epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*
abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-\
1/2*sigma_Q_order*d))^2*diff(u(x,t),x)*epsilon^zeta_order*zeta*diff(Gamma(x,t),
t)-5*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order
,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(
epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2
*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^
(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^
2*diff(Gamma(x,t),x)^2*u(x,t)^2*epsilon^eta_order*eta*Gamma(x,t)^2+epsilon^(-1/
2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/
(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2
*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/
temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(
epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon
^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),x)^2*u
(x,t)^4*epsilon^zeta_order*zeta*Gamma(x,t)^2+2*epsilon^(-1/2*eta_order)/(
epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*
m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/
(epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(
epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*(
epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4
*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),x)*u(x,t)*
epsilon^zeta_order*zeta*diff(Gamma(x,t),t)+epsilon^(-1/2*eta_order)/(epsilon^(q
*d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(
epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(
epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon
^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*Gamma(x,t
)^4*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon
^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(u(x,t),x)^2*epsilon^
zeta_order*zeta*u(x,t)^2+4*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*
d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d
))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+
zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(
epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2
*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4
*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(
-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),t)^2/d*epsilon^eta_order*eta*Gamma(x,t
)^2+2*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order
,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(
epsilon^(1/2*eta_order))/temp(x,t)*Gamma(x,t)^6*(epsilon^(1/2*q*d))^2*(epsilon^
(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d)
)^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*diff(u(x,t),t)^2*epsilon^eta_order*eta*u(x,t)^2-epsilon^(-1
/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))
/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2
*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/
temp(x,t)*Gamma(x,t)^4*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1
/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m))
)^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(u(x,t
),t)^2*epsilon^eta_order*eta*u(x,t)^2+epsilon^(-1/2*eta_order)/(epsilon^(q*d))*
epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1
/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,
q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(
epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2
*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4
*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(
-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),t)^2*u(x,t)^2*epsilon^zeta_order*zeta*
Gamma(x,t)^2-epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/
2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order
,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(
epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2
*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^
(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^
2*diff(Gamma(x,t),t)^2*u(x,t)^4*epsilon^eta_order*eta*Gamma(x,t)^2+2*epsilon^(-\
1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d)
)/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2
*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/
temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(
epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon
^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),x)^2*
epsilon^eta_order*eta*Gamma(x,t)^4*u(x,t)^2+2*epsilon^(-1/2*eta_order)/(epsilon
^(q*d))*(epsilon^(1/2*q))^2*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))*
epsilon^(1/2*m)/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*(epsilon^(-1/2*sigma_Q_order))^2/(epsilon^min(p,q,p+zeta_order
-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))*epsilon^(-1/2*p)*epsilon^(1/2*abs(m)
)*epsilon^(1/2*eta_order)*temp(x,t)/ee^2*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p
*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*diff(chempot_on_temp(x,t),x)*epsilon^sigma_Q_order*sigma_Q*
Gamma(x,t)^2*u(x,t)*diff(chempot_on_temp(x,t),t)+epsilon^(-1/2*eta_order)/(
epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*
m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/
(epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(
epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*
Gamma(x,t)^4*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2
*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(
epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(u(x,t),t)^
2*epsilon^eta_order*eta-epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*
epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/
(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order
-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs
(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*Gamma(x,t)^2*(epsilon^(1/2*q*d))^2*(
epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*
abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-\
1/2*sigma_Q_order*d))^2*diff(u(x,t),t)^2*epsilon^eta_order*eta-epsilon^(-1/2*
eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(
epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2
*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/
temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(
epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon
^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),t)^2*u
(x,t)^2*epsilon^eta_order*eta+epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^
(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m
)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+
zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(
epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2
*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4
*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(
-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),x)^2*epsilon^eta_order*eta*Gamma(x,t)^
2-2*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order
,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(
epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2
*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^
(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^
2*diff(Gamma(x,t),t)^2/d*epsilon^eta_order*eta+epsilon^(-1/2*eta_order)/(
epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*
m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/
(epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(
epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*
Gamma(x,t)^2*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2
*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(
epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(u(x,t),x)^
2*epsilon^zeta_order*zeta+2*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p
*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*
d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+
zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(
epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*Gamma(x,t)^2*(epsilon
^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*
(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))
^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(u(x,t),x)^2*epsilon^eta_order*eta+2*
epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon
^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*
epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+
1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*
eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/
4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))
^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(Gamma(
x,t),x)^2*u(x,t)^2*epsilon^eta_order*eta+epsilon^(-1/2*eta_order)/(epsilon^(q*d
))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon
^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min
(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/
(epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^
2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/
4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^
(-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),x)^2*u(x,t)^2*epsilon^zeta_order*zeta
-epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order
,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(
epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2
*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^
(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^
2*diff(Gamma(x,t),t)^2*epsilon^zeta_order*zeta*Gamma(x,t)^2+2*epsilon^(-1/2*
eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(
epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2
*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/
temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(
epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon
^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),t)^2*
epsilon^eta_order*eta*Gamma(x,t)^4-4*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*
epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1
/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,
q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(
epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2
*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4
*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(
-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),t)^2*epsilon^eta_order*eta*Gamma(x,t)^
2+2*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order
,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(
epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2
*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^
(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^
2*diff(Gamma(x,t),t)^2*epsilon^eta_order*eta+epsilon^(-1/2*eta_order)/(epsilon^
(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(
epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(
epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon
^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^
(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(
epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^
2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),t)^2*epsilon^zeta_order*
zeta-epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order
,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(
epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2
*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^
(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^
2*diff(Gamma(x,t),x)^2*epsilon^eta_order*eta+epsilon^(-1/2*eta_order)/(epsilon^
(q*d))*(epsilon^(1/2*q))^2*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))*
epsilon^(1/2*m)/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*(epsilon^(-1/2*sigma_Q_order))^2/(epsilon^min(p,q,p+zeta_order
-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))*epsilon^(-1/2*p)*epsilon^(1/2*abs(m)
)*epsilon^(1/2*eta_order)*temp(x,t)/ee^2*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p
*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*diff(chempot_on_temp(x,t),x)^2*u(x,t)^2*Gamma(x,t)^2*
epsilon^sigma_Q_order*sigma_Q+4*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*
epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1
/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,
q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(
epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2
*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4
*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(
-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),x)*u(x,t)^4*epsilon^eta_order*eta*
Gamma(x,t)^5*diff(u(x,t),t)+4*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^
(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m
)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+
zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(
epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2
*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4
*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(
-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),x)*u(x,t)*epsilon^eta_order*eta*Gamma(
x,t)*diff(u(x,t),x)+epsilon^(-1/2*eta_order)/(epsilon^(q*d))*(epsilon^(1/2*q))^
2*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^
(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*(epsilon^(-1/
2*sigma_Q_order))^2/(epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+
1/2*abs(m)))*epsilon^(-1/2*p)/(epsilon^(1/2*abs(m)))*epsilon^(1/2*eta_order)/
temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(
epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon
^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(phi(x,t),x)^2*
Gamma(x,t)^2*epsilon^sigma_Q_order*sigma_Q+epsilon^(-1/2*eta_order)/(epsilon^(q
*d))*(epsilon^(1/2*q))^2*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))*
epsilon^(1/2*m)/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*(epsilon^(-1/2*sigma_Q_order))^2/(epsilon^min(p,q,p+zeta_order
-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))*epsilon^(-1/2*p)*epsilon^(1/2*abs(m)
)*epsilon^(1/2*eta_order)*temp(x,t)/ee^2*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p
*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*diff(chempot_on_temp(x,t),x)^2*epsilon^sigma_Q_order*
sigma_Q-epsilon^(-1/2*eta_order)/(epsilon^(q*d))*(epsilon^(1/2*q))^2*epsilon^(p
*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))*epsilon^(1/2*m)/(epsilon^(1/2*abs(m)*d)
)/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)*(epsilon^(-1/2*
sigma_Q_order))^2/(epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/
2*abs(m)))*epsilon^(-1/2*p)*epsilon^(1/2*abs(m))*epsilon^(1/2*eta_order)*temp(x
,t)/ee^2*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(
epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon
^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(chempot_on_temp(x
,t),t)^2*epsilon^sigma_Q_order*sigma_Q+2*epsilon^(-1/2*eta_order)/(epsilon^(q*d
))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon
^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min
(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/
(epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^
2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/
4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^
(-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),x)*u(x,t)*epsilon^zeta_order*zeta*
Gamma(x,t)*diff(u(x,t),x)+4*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p
*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*
d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+
zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(
epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*Gamma(x,t)^4*(epsilon
^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*
(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))
^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(u(x,t),x)*epsilon^eta_order*eta*u(x,
t)*diff(u(x,t),t)+6*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*
epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/
(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order
-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs
(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*
p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*diff(Gamma(x,t),x)*u(x,t)^2*epsilon^eta_order*eta*Gamma(x,t
)^3*diff(u(x,t),t)-4*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*
epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/
(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order
-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs
(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*
p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*diff(Gamma(x,t),x)*epsilon^eta_order*eta*Gamma(x,t)^5*u(x,t
)^2*diff(u(x,t),t)-6*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*
epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/
(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order
-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs
(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*
p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*diff(Gamma(x,t),x)*epsilon^eta_order*eta*Gamma(x,t)^2*diff(
Gamma(x,t),t)*u(x,t)-epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*
epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/
(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order
-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs
(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*
p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*diff(Gamma(x,t),x)*epsilon^zeta_order*zeta*Gamma(x,t)^3*u(x
,t)*diff(u(x,t),x)-4*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*
epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/
(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order
-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs
(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*Gamma(x,t)^3*(epsilon^(1/2*q*d))^2*(
epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*
abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-\
1/2*sigma_Q_order*d))^2*diff(u(x,t),x)*epsilon^eta_order*eta*u(x,t)*diff(Gamma(
x,t),x)+2*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p
)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order
,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(
epsilon^(1/2*eta_order))/temp(x,t)*Gamma(x,t)^3*(epsilon^(1/2*q*d))^2*(epsilon^
(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d)
)^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*diff(u(x,t),x)*epsilon^zeta_order*zeta*diff(Gamma(x,t),t)*u
(x,t)^2+4*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p
)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order
,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(
epsilon^(1/2*eta_order))/temp(x,t)*Gamma(x,t)^6*(epsilon^(1/2*q*d))^2*(epsilon^
(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d)
)^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*diff(u(x,t),x)*epsilon^eta_order*eta*u(x,t)^3*diff(u(x,t),t
)+2*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order
,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(
epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2
*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^
(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^
2*diff(Gamma(x,t),x)*u(x,t)^3*epsilon^zeta_order*zeta*Gamma(x,t)^3*diff(u(x,t),
x)+2*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order
,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(
epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2
*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^
(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^
2*diff(Gamma(x,t),x)*u(x,t)^3*epsilon^zeta_order*zeta*diff(Gamma(x,t),t)*Gamma(
x,t)^2+8*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)
/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order
,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(
epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2
*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^
(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^
2*diff(Gamma(x,t),x)*u(x,t)^3*epsilon^eta_order*eta*Gamma(x,t)^3*diff(u(x,t),x)
+4*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order
,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(
epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2
*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^
(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^
2*diff(Gamma(x,t),x)*u(x,t)^5*epsilon^eta_order*eta*diff(Gamma(x,t),t)*Gamma(x,
t)^4+epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order
,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(
epsilon^(1/2*eta_order))/temp(x,t)*Gamma(x,t)^4*(epsilon^(1/2*q*d))^2*(epsilon^
(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d)
)^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*diff(u(x,t),t)*epsilon^zeta_order*zeta*u(x,t)*diff(u(x,t),x
)+epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order
,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(
epsilon^(1/2*eta_order))/temp(x,t)*Gamma(x,t)^3*(epsilon^(1/2*q*d))^2*(epsilon^
(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d)
)^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*diff(u(x,t),t)*epsilon^zeta_order*zeta*u(x,t)*diff(Gamma(x,
t),t)-2*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/
(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order
,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(
epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2
*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^
(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^
2*diff(Gamma(x,t),t)*u(x,t)^3*epsilon^eta_order*eta*Gamma(x,t)^3*diff(u(x,t),t)
+epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order
,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(
epsilon^(1/2*eta_order))/temp(x,t)*Gamma(x,t)^3*(epsilon^(1/2*q*d))^2*(epsilon^
(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d)
)^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*diff(u(x,t),t)*epsilon^zeta_order*zeta*u(x,t)^2*diff(Gamma(
x,t),x)-2*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p
)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order
,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(
epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2
*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^
(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^
2*diff(Gamma(x,t),t)*u(x,t)*epsilon^eta_order*eta*Gamma(x,t)*diff(u(x,t),t)-2*
epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon
^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*
epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+
1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*
eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/
4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))
^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(Gamma(
x,t),x)*epsilon^zeta_order*zeta*Gamma(x,t)^2*u(x,t)*diff(Gamma(x,t),t)-2*
epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon
^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*
epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+
1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*
eta_order))/temp(x,t)/d*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(
1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)
))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(
Gamma(x,t),x)^2*u(x,t)^6*epsilon^eta_order*eta*Gamma(x,t)^4-4*epsilon^(-1/2*
eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(
epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2
*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/
temp(x,t)/d*Gamma(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1
/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m))
)^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(u(x,t
),x)*epsilon^eta_order*eta*diff(Gamma(x,t),t)+4*epsilon^(-1/2*eta_order)/(
epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*
m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/
(epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(
epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*(
epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4
*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),x)*epsilon^
eta_order*eta*Gamma(x,t)^4*diff(Gamma(x,t),t)*u(x,t)+4*epsilon^(-1/2*eta_order)
/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/
2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d
)/(epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(
epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)/d*
(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/
4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),x)^2*u(x,t)^
4*epsilon^eta_order*eta*Gamma(x,t)^4+4*epsilon^(-1/2*eta_order)/(epsilon^(q*d))
*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(
1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p
,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(
epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*Gamma(x,t)^5*(epsilon
^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*
(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))
^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(u(x,t),x)*epsilon^eta_order*eta*diff
(Gamma(x,t),t)*u(x,t)^4+4*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d
)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d)
)/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+
zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(
epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*Gamma(x,t)^3*(epsilon
^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*
(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))
^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(u(x,t),x)*epsilon^eta_order*eta*diff
(Gamma(x,t),t)*u(x,t)^2-4*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d
)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d)
)/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+
zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(
epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*Gamma(x,t)^5*(epsilon
^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*
(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))
^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(u(x,t),x)*epsilon^eta_order*eta*u(x,
t)^2*diff(Gamma(x,t),t)+4*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d
)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d)
)/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+
zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(
epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2
*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4
*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(
-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),x)*u(x,t)^5*epsilon^eta_order*eta*
Gamma(x,t)^5*diff(u(x,t),x)-2*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^
(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m
)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+
zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(
epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)/d*(epsilon^(1/2*q*d))
^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1
/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon
^(-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),t)^2*u(x,t)^4*epsilon^eta_order*eta*
Gamma(x,t)^4-4*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(
1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^
(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-
eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(
m)))/(epsilon^(1/2*eta_order))/temp(x,t)/d*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2
*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*diff(Gamma(x,t),t)^2*u(x,t)^2*epsilon^eta_order*eta*Gamma(x
,t)^2-4*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/
(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order
,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(
epsilon^(1/2*eta_order))/temp(x,t)*Gamma(x,t)^5*(epsilon^(1/2*q*d))^2*(epsilon^
(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d)
)^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*diff(u(x,t),t)*epsilon^eta_order*eta*u(x,t)*diff(Gamma(x,t)
,t)+6*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order
,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(
epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2
*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^
(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^
2*diff(Gamma(x,t),x)*u(x,t)^3*epsilon^eta_order*eta*diff(Gamma(x,t),t)*Gamma(x,
t)^2-4*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order
,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(
epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2
*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^
(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^
2*diff(Gamma(x,t),x)*u(x,t)^3*epsilon^eta_order*eta*Gamma(x,t)^5*diff(u(x,t),x)
-8*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order
,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(
epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2
*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^
(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^
2*diff(Gamma(x,t),x)*u(x,t)^3*epsilon^eta_order*eta*Gamma(x,t)^4*diff(Gamma(x,t
),t)+4*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order
,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(
epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2
*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^
(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^
2*diff(Gamma(x,t),x)^2/d*epsilon^eta_order*eta*Gamma(x,t)^2*u(x,t)^2-2*epsilon^
(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*
d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^
(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/
2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/
temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(
epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon
^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),x)^2/d
*epsilon^eta_order*eta*Gamma(x,t)^4*u(x,t)^2+4*epsilon^(-1/2*eta_order)/(
epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*
m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/
(epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(
epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*
Gamma(x,t)^5*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2
*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(
epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(u(x,t),t)*
epsilon^eta_order*eta*u(x,t)^3*diff(Gamma(x,t),t)+6*epsilon^(-1/2*eta_order)/(
epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*
m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/
(epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(
epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*
Gamma(x,t)^3*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2
*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(
epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(u(x,t),t)*
epsilon^eta_order*eta*diff(Gamma(x,t),t)*u(x,t)-2*epsilon^(-1/2*eta_order)/(
epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*
m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/
(epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(
epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)*(
epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4
*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),t)/d*epsilon
^eta_order*eta*Gamma(x,t)^5*diff(u(x,t),x)-2*epsilon^(-1/2*eta_order)/(epsilon^
(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(
epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(
epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon
^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)/d*Gamma(x
,t)^6*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(
epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon
^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(u(x,t),x)^2*
epsilon^eta_order*eta*u(x,t)^4-4*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*
epsilon^(p*d)*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1
/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,
q,p+zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(
epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)/d*Gamma(x,t)^4*(
epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4
*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(u(x,t),x)^2*epsilon^
eta_order*eta*u(x,t)^2+2*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)
*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))
/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+
zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(
epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)/d*Gamma(x,t)^6*(
epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4
*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*
eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(u(x,t),x)^2*epsilon^
eta_order*eta*u(x,t)^2-4*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)
*epsilon^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))
/(epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+
zeta_order-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(
epsilon^(1/2*abs(m)))/(epsilon^(1/2*eta_order))/temp(x,t)/d*(epsilon^(1/2*q*d))
^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1
/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon
^(-1/2*sigma_Q_order*d))^2*diff(Gamma(x,t),x)*u(x,t)*epsilon^eta_order*eta*diff
(Gamma(x,t),t)-4*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon
^(1/2*p)/(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(
epsilon^(eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-
eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(
m)))/(epsilon^(1/2*eta_order))/temp(x,t)/d*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2
*p*d))^2*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(
epsilon^(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*
sigma_Q_order*d))^2*diff(Gamma(x,t),x)^2*u(x,t)^4*epsilon^eta_order*eta*Gamma(x
,t)^2+4*epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/
(epsilon^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(
eta_order*d))*epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order
,q+m+abs(m),q+1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(
epsilon^(1/2*eta_order))/temp(x,t)*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2
*(epsilon^(1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^
(1/4*abs(m)))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^
2*diff(Gamma(x,t),t)/d*epsilon^eta_order*eta*Gamma(x,t)^3*diff(u(x,t),x)+4*
epsilon^(-1/2*eta_order)/(epsilon^(q*d))*epsilon^(p*d)*epsilon^(1/2*p)/(epsilon
^(1/2*m*d))/(epsilon^(1/2*m))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*
epsilon^(sigma_Q_order*d)/(epsilon^min(p,q,p+zeta_order-eta_order,q+m+abs(m),q+
1/2*m+1/2*abs(m)))/(epsilon^(-1/2*p))/(epsilon^(1/2*abs(m)))/(epsilon^(1/2*
eta_order))/temp(x,t)/d*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(
1/4*m*d))^2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)
))^2*(epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(
Gamma(x,t),t)^2*u(x,t)^2*epsilon^eta_order*eta*Gamma(x,t)^4-2*epsilon^(-1/2*
eta_order)/(epsilon^(q*d))*(epsilon^(1/2*q))^2*epsilon^(p*d)*epsilon^(1/2*p)/(
epsilon^(1/2*m*d))/(epsilon^(1/2*abs(m)*d))/(epsilon^(eta_order*d))*epsilon^(
sigma_Q_order*d)*(epsilon^(-1/2*sigma_Q_order))^2/(epsilon^min(p,q,p+zeta_order
-eta_order,q+m+abs(m),q+1/2*m+1/2*abs(m)))*epsilon^(-1/2*p)*epsilon^(1/2*
eta_order)/ee*(epsilon^(1/2*q*d))^2*(epsilon^(-1/2*p*d))^2*(epsilon^(1/4*m*d))^
2*(epsilon^(1/4*m))^2*(epsilon^(1/4*abs(m)*d))^2*(epsilon^(1/4*abs(m)))^2*(
epsilon^(1/2*eta_order*d))^2*(epsilon^(-1/2*sigma_Q_order*d))^2*diff(
chempot_on_temp(x,t),t)*epsilon^sigma_Q_order*sigma_Q*diff(phi(x,t),x)*Gamma(x,
t)*u(x,t)]:

# Test that nondim_orders contains the correct definitions
eval({abs(m),p,q,sigma_Q_order,eta_order,zeta_order}, nondim_orders):
if not type(%,set(numeric)) then
  error("Parameter 'nondim_orders' must be a set/list of the form name=numeric with a name for each of the following: {m,p,q,sigma_Q_order,eta_order,zeta_order}"):
end if:

# Test that abs(m), p, and q are non-negative integers
eval({abs(m),p,q}, nondim_orders):
if not type(%,set(nonnegint)) then
  error("The parameter 'm' in 'nondim_orders' must be a non-zero integer, and the parameters 'p' and 'q' in 'nondim_orders' must by non-negative integers"):
end if:

# Test that m \neq 0
eval(m, nondim_orders):
if % = 0 then
  error("'m' in 'nondim_orders' must be non-zero integer."):
end if:

eval(zeta_order-eta_order, nondim_orders):
if % < 0 then
  error("Equations were derived under the assumption 'zeta_order' \ge 'eta_order'"):
end if:

eval([m, q], nondim_orders):
if %[1] < -1 and %[2] = 0 then
  error("'nondim_orders' with m < -1 and q = 0 is not supported; thermodynamics would require T_1 to depend on n_(1+abs(m)) and P_(1+abs(m)), which breaks the multiple scales approach for abs(m)>1"):
end if:

# Apply nondim_orders to epsilon orders in PDEs
PDEs := simplify(eval(PDEs, nondim_orders)):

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

# Insert electric potential
phi = unapply(AA/(-ee)*(Gamma(x,t)*n(x,t) + 1/3*epsilon*d1*d2*diff(Gamma(x,t)*n(x,t),x,x)),x,t):
PDEs := eval(PDEs,%):

# Insert definition of Gamma
Gamma = unapply(1/sqrt(1-u(x,t)^2),x,t):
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

## Specify factors of epsilon (see writeup for meaning of m, p, q, etc)
nondim_orders := {m=1,p=0,q=0,sigma_Q_order=0,eta_order=0,zeta_order=0}:

## Adiabatic or isothermal conditions
adiabatic := false:

Graphene:-Graphene(2, 't_num'=2, ':-nondim_orders'=nondim_orders):
pdes := %:

# Define a Kronecker delta function
# Source: https://stackoverflow.com/questions/15389034/is-there-a-kronecker-symbol-in-maple
delta := (m,n)-> `if`(evalb(m < n)::truefalse, # check if the two inputs can be compared
  `if`(m=n,1,0), # if they can be compared, check for equality
  'procname'(m,n)): # otherwise, return delta(m,n)

# Define indicator function mapping true->1 and false->0
indicator := x -> eval(x, [true=1,false=0]):

# If in the Fermi-regime with m=-1, the thermodynamics requires P__1 depends on (T0/mu0)^2, which changes additional equations
eval(m, nondim_orders):
if % = -1 then
  P1_corrections_delta := 1:
else
  P1_corrections_delta := 0:
end if:

# If in the Fermi-regime, the sigma_Q*chempot and sigma_Q*temp terms are the same order as the sigma_Q*AA term and must be included
eval(m, nondim_orders):
if % < 0 then
  Thermo_sigma_Q_delta := 1:
else
  Thermo_sigma_Q_delta := 0:
end if:

# If in the adiabatic Fermi-regime with m=-1, the thermodynamics requires T__1 depends on P__2 and n__2, which changes the way equations are eliminated
eval(m, nondim_orders):
if % = -1 and adiabatic then
  T1_corrections_delta := 1:
else
  T1_corrections_delta := 0:
end if:

# Define nondim_orders dependent dissipative parameters
sigma_Q_delta := eval(sigma_Q*delta(q,0), nondim_orders):
eta_delta := eval(eta*delta(p,0),nondim_orders):
if eval(zeta_order > eta_order, nondim_orders) then
  zeta_delta := 0:
else
  zeta_delta := eval(zeta*delta(p,0),nondim_orders):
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

# Check form of equations
clean_pdes :=
[[
diff(n__1(x,t__0,t__1),t__0)+Gamma^2*n0*u0*diff(u__1(x,t__0,t__1),t__0)+u0*diff(n__1(x,t__0,t__1),x)+n0*Gamma^2*diff(u__1(x,t__0,t__1),x)=0,
Gamma^2*diff(e__1(x,t__0,t__1),t__0)+Gamma^2*u0^2*diff(P__1(x,t__0,t__1),t__0)+2*u0*(e0+P0)*Gamma^4*diff(u__1(x,t__0,t__1),t__0)+(1+u0^2)*(e0+P0)*Gamma^4*diff(u__1(x,t__0,t__1),x)+u0*Gamma^2*diff(e__1(x,t__0,t__1)+P__1(x,t__0,t__1),x)+AA*n0*u0*Gamma^2*diff(n__1(x,t__0,t__1),x)+AA*n0^2*u0^2*Gamma^4*diff(u__1(x,t__0,t__1),x)=0,
Gamma^3*(e0+P0)*diff(u__1(x,t__0,t__1),t__0)+Gamma*u0*diff(P__1(x,t__0,t__1),t__0)+u0*Gamma^3*(e0+P0)*diff(u__1(x,t__0,t__1),x)+Gamma*diff(P__1(x,t__0,t__1),x)+AA*n0*Gamma*diff(n__1(x,t__0,t__1),x)+AA*n0^2*u0*Gamma^3*diff(u__1(x,t__0,t__1),x)=0
],
[
diff(n__2(x,t__0,t__1),t__0)+Gamma^2*n0*u0*diff(u__2(x,t__0,t__1),t__0)+u0*diff(n__2(x,t__0,t__1),x)+n0*Gamma^2*diff(u__2(x,t__0,t__1),x)
=-diff(n__1(x,t__0,t__1),t__1)-n0*u0*Gamma^2*diff(u__1(x,t__0,t__1),t__1)-u0*u__1(x,t__0,t__1)*Gamma^2*diff(n__1(x,t__0,t__1),t__0)-Gamma^2*(Gamma^2*(1+2*u0^2)*n0*u__1(x,t__0,t__1)+u0*n__1(x,t__0,t__1))*diff(u__1(x,t__0,t__1),t__0)-Gamma^2*(u0*Gamma^2*(2+u0^2)*n0*u__1(x,t__0,t__1)+n__1(x,t__0,t__1)+n0*u0*u__1(x,t__0,t__1))*diff(u__1(x,t__0,t__1),x)-Gamma^2*u__1(x,t__0,t__1)*diff(n__1(x,t__0,t__1),x)+Gamma*u0*AA*sigma_Q_delta/ee^2*diff(n__1(x,t__0,t__1),t__0,x)+Gamma*AA*sigma_Q_delta/ee^2*diff(n__1(x,t__0,t__1),x,x)+Gamma^3*u0*AA*sigma_Q_delta/ee^2*n0*(diff(u__1(x,t__0,t__1),x,x)+u0*diff(u__1(x,t__0,t__1),t__0,x))+Thermo_sigma_Q_delta*Gamma*sigma_Q_delta/ee^2*(u0^2*diff(chempot__1(x,t__0,t__1),t__0,t__0)+2*u0*diff(chempot__1(x,t__0,t__1),t__0,x)+diff(chempot__1(x,t__0,t__1),x,x))-Thermo_sigma_Q_delta*Gamma*sigma_Q_delta/ee^2*mu0/T0*(u0^2*diff(temp__1(x,t__0,t__1),t__0,t__0)+2*u0*diff(temp__1(x,t__0,t__1),t__0,x)+diff(temp__1(x,t__0,t__1),x,x)),
Gamma^2*diff(e__2(x,t__0,t__1),t__0)+Gamma^2*u0^2*diff(P__2(x,t__0,t__1),t__0)+2*u0*(e0+P0)*Gamma^4*diff(u__2(x,t__0,t__1),t__0)+(1+u0^2)*(e0+P0)*Gamma^4*diff(u__2(x,t__0,t__1),x)+u0*Gamma^2*diff(e__2(x,t__0,t__1)+P__2(x,t__0,t__1),x)+AA*n0*u0*Gamma^2*diff(n__2(x,t__0,t__1),x)+AA*n0^2*u0^2*Gamma^4*diff(u__2(x,t__0,t__1),x)
=-2*(e0+P0)*u0*Gamma^4*diff(u__1(x,t__0,t__1),t__1)-Gamma^2*diff(e__1(x,t__0,t__1),t__1)-Gamma^2*u0^2*diff(P__1(x,t__0,t__1),t__1)-2*(e0+P0)*Gamma^6*(1+3*u0^2)*u__1(x,t__0,t__1)*diff(u__1(x,t__0,t__1),t__0)-2*(e__1(x,t__0,t__1)+P__1(x,t__0,t__1))*Gamma^4*u0*diff(u__1(x,t__0,t__1),t__0)-2*u0*u__1(x,t__0,t__1)*Gamma^4*diff(e__1(x,t__0,t__1)+P__1(x,t__0,t__1),t__0)-2*(3+u0^2)*u0*u__1(x,t__0,t__1)*Gamma^6*(e0+P0)*diff(u__1(x,t__0,t__1),x)-Gamma^4*(1+u0^2)*(e__1(x,t__0,t__1)+P__1(x,t__0,t__1))*diff(u__1(x,t__0,t__1),x)-(1+u0^2)*u__1(x,t__0,t__1)*Gamma^4*diff(e__1(x,t__0,t__1)+P__1(x,t__0,t__1),x)+Gamma^5*u0*(zeta_delta+2*eta_delta*(1-1/d))*(u0^2*diff(u__1(x,t__0,t__1),t__0,t__0)+2*u0*diff(u__1(x,t__0,t__1),t__0,x)+diff(u__1(x,t__0,t__1),x,x))-AA*n0*u__1(x,t__0,t__1)*Gamma^4*diff(n__1(x,t__0,t__1),x)-AA*u0*n__1(x,t__0,t__1)*Gamma^2*diff(n__1(x,t__0,t__1),x)-AA*n0*u0*Gamma^2*d1*d2/3*diff(n__1(x,t__0,t__1),x,x,x)-2*AA*n0^2*u0*(1+u0^2)*u__1(x,t__0,t__1)*Gamma^6*diff(u__1(x,t__0,t__1),x)-2*AA*n0*u0^2*n__1(x,t__0,t__1)*Gamma^4*diff(u__1(x,t__0,t__1),x)-AA*n0^2*u0^2*Gamma^4*d1*d2/3*diff(u__1(x,t__0,t__1),x,x,x)-AA*n0*u0^2*u__1(x,t__0,t__1)*Gamma^4*diff(n__1(x,t__0,t__1),x),
Gamma^3*(e0+P0)*diff(u__2(x,t__0,t__1),t__0)+Gamma*u0*diff(P__2(x,t__0,t__1),t__0)+u0*Gamma^3*(e0+P0)*diff(u__2(x,t__0,t__1),x)+Gamma*diff(P__2(x,t__0,t__1),x)+AA*n0*Gamma*diff(n__2(x,t__0,t__1),x)+AA*n0^2*u0*Gamma^3*diff(u__2(x,t__0,t__1),x)
=-(e0+P0)*Gamma^3*diff(u__1(x,t__0,t__1),t__1)-u0*Gamma*diff(P__1(x,t__0,t__1),t__1)-Gamma^3*(2*u0*u__1(x,t__0,t__1)*Gamma^2*(e0+P0)+(e__1(x,t__0,t__1)+P__1(x,t__0,t__1)))*diff(u__1(x,t__0,t__1),t__0)-u__1(x,t__0,t__1)*Gamma*diff(P__1(x,t__0,t__1),t__0)-Gamma^3*(u0*(e__1(x,t__0,t__1)+P__1(x,t__0,t__1))+(1+u0^2)*u__1(x,t__0,t__1)*Gamma^2*(e0+P0))*diff(u__1(x,t__0,t__1),x)-AA*n__1(x,t__0,t__1)*Gamma*diff(n__1(x,t__0,t__1),x)-AA*n0*Gamma*d1*d2/3*diff(n__1(x,t__0,t__1),x,x,x)-AA*n0^2*(1+u0^2)*u__1(x,t__0,t__1)*Gamma^5*diff(u__1(x,t__0,t__1),x)-AA*n0^2*u0*Gamma^3*d1*d2/3*diff(u__1(x,t__0,t__1),x,x,x)-2*AA*n0*u0*n__1(x,t__0,t__1)*Gamma^3*diff(u__1(x,t__0,t__1),x)+Gamma^4*(zeta_delta+2*eta_delta*(1-1/d))*(u0^2*diff(u__1(x,t__0,t__1),t__0,t__0)+2*u0*diff(u__1(x,t__0,t__1),t__0,x)+diff(u__1(x,t__0,t__1),x,x))
]]:

[pdes[1,1..3],pdes[2,1..3]] - clean_pdes:

convert(%,diff):
eval(%, Gamma=1/sqrt(1-u0^2)):
map2(map, x->lhs(x)-rhs(x), %):
radnormal(%):
CodeTools:-Test(%, [[0,0,0],[0,0,0]], label="Check Form of Equations", quiet=true):

# Separate entropy divergence from pdes
entropy_div := [pdes[1,4],pdes[2,4]]:
if adiabatic then
  pdes := [pdes[1,1..3],pdes[2,1..3]]:
else
  pdes := [pdes[1,[1,3]],pdes[2,[1,3]]]:
end if:

## Check entropy divergence
eval(entropy_div[2], Gamma = 1/sqrt(1-u0^2)):
calculated_entropy_div := eval(%,u0=0):

# Define useful combination of parameters (see nondim_orders of entropy divergence)
min_order := min(p,p+zeta_order-eta_order,q,q+m/2+abs(m)/2,q+m+abs(m)):

# Known form of entropy divergence for u0=0
D[1](s__1)(x,t__0,t__1) =
((D[1](chempot__1)(x,t__0,t__1)-mu0/T0*D[1](temp__1)(x,t__0,t__1))*delta(q+m+abs(m),min_order)
  +AA*D[1](n__1)(x,t__0,t__1)*delta(q,min_order))^2*sigma_Q/ee^2/T0
+1/T0*D[1](u__1)(x,t__0,t__1)^2*(zeta*delta(p+zeta_order-eta_order,min_order)+2*eta*(1-1/d)*delta(p,min_order)):

# Compare calculated and known forms
%-calculated_entropy_div:

eval(%, nondim_orders): # Apply nondim_orders

verify(lhs(%)-rhs(%),0,simplify):
CodeTools:-Test(%, true, label="Check Entropy Divergence", quiet=true):

## Check cleaner form of first-order solutions

## Define thermodynamic expansion of pressure P in terms of mu and T
## For Dirac (m>0):
## P = T_0^(d+1)*(C__0+eps^m*C__1*(mu/T)^2+eps^(2*m)*C__2*(mu/T)^4)
## For Fermi (m<0):
## P = abs(mu_0)^(d+1)*(C__0+eps^(-m)*C__1*(T/mu)^2+eps^(-2*m)*C__2*(T/mu)^4)
## For Fermi, m=-1, we have
#C__0 := 8*surfNsphere__dMinus1/(2*Pi*hbar*v__F)*(1/(2*(d+1)*d)):
#C__1 := 8*surfNsphere__dMinus1/(2*Pi*hbar*v__F)*(Pi^2/12):
#C__2 := 8*surfNsphere__dMinus1/(2*Pi*hbar*v__F)*(7*Pi^4/720):

# Thermodynamic Relations
if adiabatic then
  eval['recurse'](pdes, {
    e0 = P0*d,
    e__1 =       ((x,t0,t1) -> P__1(x,t0,t1)*d),
    chempot__1 = ((x,t0,t1) -> mu0*(n__1(x,t0,t1)/n0/d*(1+delta(m,-1)*(d-1)) - P__1(x,t0,t1)/P0*(d-1)/(d+1)*delta(m,-1))*Heaviside(-m)
                              +mu0*(n__1(x,t0,t1)/n0 - P__1(x,t0,t1)/P0*(d-1)/(d+1) + (mu0/T0)^2*(C__1/C__0*(d-1)/(d+1)-2*C__2/C__1)*delta(m,1))*Heaviside(m)),
    temp__1 =    ((x,t0,t1) -> T0*(-(d-1)*chempot__1(x,t0,t1)/mu0+d/2*C__0/C__1*(mu0/T0)^2*(P__2(x,t0,t1)/P0-n__2(x,t0,t1)/n0*(d+1)/d-chempot__1(x,t0,t1)^2/mu0^2*(d+1)/2-3/d*C__2/C__0*(T0/mu0)^4))*delta(m,-1)*Heaviside(-m)
                              +T0/(d+1)*(P__1(x,t0,t1)/P0-C__1/C__0*(mu0/T0)^2*delta(m,1))*Heaviside(m)),
    e__2 =       ((x,t0,t1) -> P__2(x,t0,t1)*d)
  }):
else
  eval['recurse'](pdes, {
    e0 = P0*d,
    e__1 =       ((x,t0,t1) -> P__1(x,t0,t1)*d),
    e__2 =       ((x,t0,t1) -> P__2(x,t0,t1)*d),
    temp__1 =    ((x,t0,t1) -> T1),
    chempot__1 = ((x,t0,t1) -> P0/n0*(d+1)/d*(n__1(x,t0,t1)/n0 - C__1/C__0*(d-1)/(d+1)*(T0/mu0)^2*delta(m,-1))*Heaviside(-m)
                              +mu0*(n__1(x,t0,t1)/n0 - 2*C__2/C__1*(mu0/T0)^2*delta(m,1))*Heaviside(m)),
    P__1 =       ((x,t0,t1) -> P0*(n__1(x,t0,t1)/n0*(d+1)/d + C__1/C__0/d*(T0/mu0)^2*delta(m,-1))*Heaviside(-m)
                              +P0*(C__1/C__0*(mu0/T0)^2*delta(m,1))*Heaviside(m)),
    P__2 =       ((x,t0,t1) -> P0*(n__2(x,t0,t1)/n0*(d+1)/d + n__1(x,t0,t1)^2/n0^2*(d+1)/2/d^2 + C__1/C__0*(d-1)/d^2*(T0/mu0)^2*(n__1(x,t0,t1)/n0 - 3/2*C__1/C__0*(d-1)/(d+1)*(T0/mu0)^2)*delta(m,-1) + 3*C__2/C__0/d*(T0/mu0)^4*delta(m,-1) + 1/d*C__1/C__0*(T0/mu0)^2*delta(m,-2))*Heaviside(-m)
                              +P0*(2*n__1(x,t0,t1)/n0*C__1/C__0*(mu0/T0)^2*delta(m,1) - 3*C__2/C__0*(mu0/T0)^4*delta(m,1) + C__1/C__0*(mu0/T0)^2*delta(m,2))*Heaviside(m))
  }):
  if eval(m,nondim_orders)>0 then
    eval(%, mu0 = n0/2/C__1/T0^(d-1)):
  end if:
end if:

eval(%, nondim_orders): # Apply nondim_orders

# Move to lhs
pdes := map2(map,x -> lhs(x) - rhs(x) = 0, %):

{Gamma = 1/sqrt(1-u0^2),
K0 = (d+1)/d*indicator(adiabatic or eval(m,nondim_orders)<0),
v0 = (-u0*(d-1)/(d-u0^2)+sqrt(d)/Gamma^2/(d-u0^2)*sqrt(1+AA*Gamma^2*n0^2/P0/(d+1)*(d-u0^2)))*indicator(adiabatic)
        + (u0*(K0-(d+1))+1/Gamma*sqrt(K0*(d+1)/Gamma^2+AA*n0^2/P0*(d+1-K0*u0^2)))/(d+1-u0^2*K0)*indicator(not adiabatic),
n__1 = ((x,t__0,t__1) -> n1(x+v0*t__0,t__1)+_F3(t__1)+_F4(x-u0*t__0,t__1)*indicator(adiabatic)),
P__1 = ((x,t__0,t__1) -> P0*(d+1)/d/n0*n1(x+v0*t__0,t__1)+_F2(t__1)-AA*n0*Gamma^2*_F4(x-u0*t__0,t__1)), # only applied for adiabatic since, for isothermal, P__1 substitution was already made
u__1 = ((x,t__0,t__1) -> -1/n0/Gamma^2*(v0+u0)/(1+u0*v0)*n1(x+v0*t__0,t__1)+_F1(t__1))}:

eval['recurse'](pdes[1],%):
eval(%, nondim_orders): # Apply nondim_orders
eval(%, Gamma = 1/sqrt(1-u0^2)):
expand(%):
simplify(%):

convert(%,set):
CodeTools:-Test(%,{0=0},label="Check cleaner form of first-order solutions", quiet=true):

## Check combination of first-order equations
pdes[1]:

if adiabatic then
  Gamma^2*AA*n0*d*diff(%[1],x) +diff(%[2],x)+u0*diff(%[2],t__0)
    -Gamma*((u0^2+d)*diff(%[3],t__0) + u0*(d+1)*diff(%[3],x)):
  diff(%, t__0) + u0*diff(%,x):
else
  Gamma^2*d*(AA*n0*diff(%[1],x)+P0/n0*K0*(u0*diff(%[1],t__0)+diff(%[1],x)))-Gamma*d*(diff(%[2],t__0)+u0*diff(%[2],x)):
end if:
lhs(%)-rhs(%):
comb_result := %:

# Check cleaner form
u__1(x,t__0,t__1): # place this here for convience
if adiabatic then
  Gamma^2*(d+1)*P0*(u0^2-d)*diff(%, t__0$2)-2*Gamma^2*(d+1)*P0*u0*(d-1)*diff(%,x,t__0)+(AA*n0^2*d+Gamma^2*(d+1)*P0*(1-d*u0^2))*diff(%, x$2):
  Gamma^2*(diff(%, t__0) + u0*diff(%, x)):
else
 Gamma^2*d*((AA*n0^2+Gamma^2*P0*(K0-u0^2*(d+1)))*diff(%,x$2)+2*Gamma^2*P0*u0*(K0-(d+1))*diff(%,x,t__0)+Gamma^2*P0*(K0*u0^2-(d+1))*diff(%,t__0$2)):
end if:
comb_clean := %:

comb_result - comb_clean:

eval(%, Gamma=1/sqrt(1-u0^2)):
eval(%, K0 = (d+1)/d*Heaviside(-m)):
eval(%, nondim_orders):
radnormal(%):
expand(%):
simplify(%):

CodeTools:-Test(%,0,label="Check combination of first-order equations", quiet=true):

## Verify cleaner form is equivalent (assuming n__2,u__2,P__2 right moving waves at speed v0)

# Only consider third-order equation
pdes[2]:

# Combine equations assuming travelling waves
if adiabatic then
  DiracEq:=
  Gamma^2*AA*n0*d*%[1]+%[2]*(1+u0*v0)
    -Gamma*%[3]*(v0*(u0^2+d) + u0*(d+1)):

  pdes[2]:
  FermiTerms:=-%[2]*(1+u0*v0)+Gamma*%[3]*(v0*(u0^2+d)+u0*(d+1))
    +AA*d*n0^2/P0/(d+1)*(Gamma*u0*%[3]-%[2]):

  (u0+v0)*DiracEq+T1_corrections_delta*Gamma/2*C__0/C__1*sigma_Q_delta/ee^2*mu0^3/T0^2*(d+1)/n0*(1+u0*v0)^2*diff(FermiTerms,x):
else
  Gamma^2*d*(AA*n0+P0/n0*K0*(1+u0*v0))*%[1]-Gamma*d*(u0+v0)*%[2]:
  DiracEq:=eval(%, K0 = (d+1)/d*Heaviside(-m)):

  pdes[2]:
  FermiTerms:=0:

  DiracEq:
end if:

# Travelling wave solutions
eval(%, {
  n__2 = ((x,t0,t1) -> n2(x+v0*t0,t1)),
  u__2 = ((x,t0,t1) -> u2(x+v0*t0,t1)),
  P__2 = ((x,t0,t1) -> P2(x+v0*t0,t1)) # only applied for adiabatic since, for isothermal, P__2 substitution was already made
}):

# Insert first-order solutions
eval['recurse'](%, {
  K0 = (d+1)/d*indicator(adiabatic or eval(m,nondim_orders)<0),
  v0 = (-u0*(d-1)/(d-u0^2)+sqrt(d)/Gamma^2/(d-u0^2)*sqrt(1+AA*Gamma^2*n0^2/P0/(d+1)*(d-u0^2)))*indicator(adiabatic)
          + (u0*(K0-(d+1))+1/Gamma*sqrt(K0*(d+1)/Gamma^2+AA*n0^2/P0*(d+1-K0*u0^2)))/(d+1-u0^2*K0)*indicator(not adiabatic),
  n__1 = ((x,t__0,t__1) -> n1(x+v0*t__0,t__1)),
  P__1 = ((x,t__0,t__1) -> P0*(d+1)/d/n0*n1(x+v0*t__0,t__1)+P1_corrections_delta*P0*(C__1/C__0/d*(T0/mu0)^2)), # only applied for adiabatic since, for isothermal, P__1 substitution was already made
  u__1 = ((x,t__0,t__1) -> -1/n0/Gamma^2*(v0+u0)/(1+u0*v0)*n1(x+v0*t__0,t__1)+U1)}
):
result_assume := eval(%, nondim_orders): # Apply nondim_orders

# Replace argument with left-moving coordinate
v0*t__0+x=X:
eval['recurse'](%, {
  K0 = (d+1)/d*indicator(adiabatic or eval(m,nondim_orders)<0),
  v0 = (-u0*(d-1)/(d-u0^2)+sqrt(d)/Gamma^2/(d-u0^2)*sqrt(1+AA*Gamma^2*n0^2/P0/(d+1)*(d-u0^2)))*indicator(adiabatic)
          + (u0*(K0-(d+1))+1/Gamma*sqrt(K0*(d+1)/Gamma^2+AA*n0^2/P0*(d+1-K0*u0^2)))/(d+1-u0^2*K0)*indicator(not adiabatic)
}):
eval(%, nondim_orders): # Apply nondim_orders
result_assume := subs(%, result_assume):

## Cleaner form of KdV
if adiabatic then
  coefficients:=
  {
  A = 2*Gamma^2*(u0+v0)/(1+u0*v0)*P0*(d+1)/n0*(v0*(d-u0^2)+u0*(d-1)),
  B = -Gamma^2*P0*(d+1)/n0^2*(u0+v0)/(1+u0*v0)*(d-1)/d*(3*d*(u0+v0)^2-(1+u0*v0)^2),
  C = -AA*n0*d*d1*d2/3*(u0+v0)/(1+u0*v0),
  F = Gamma^2*P0*(d+1)/n0*(u0+v0)/(1+u0*v0)*(2*U1*Gamma^2*(d-1)*(u0+v0)*(1+u0*v0) +P1_corrections_delta/d*C__1/C__0*(T0/mu0)^2*(d*(u0+v0)^2-(1+u0*v0)^2)),
  G = -d*Gamma*(1+u0*v0)/n0*((n0^2*AA^2/(1+u0*v0)+mu0*AA*n0/d*Gamma^2*(1+u0*v0)*Heaviside(-m-1.5))*sigma_Q_delta/ee^2+Gamma^2*(u0+v0)^2*(zeta_delta+2*eta_delta*(1-1/d)))
  }:
  coefficients := eval(coefficients, nondim_orders): # Apply nondim_orders
else
  coefficients:=
  {
  A = 2*Gamma^2*(u0+v0)/(1+u0*v0)*P0*d/n0*(v0*(d+1-u0^2*K0)+u0*(d+1-K0)),
  B = -Gamma^2*P0/n0^2/d*(u0+v0)/(1+u0*v0)*(d^2*(u0+v0)^2*(4*(d+1)-K0*(d+3))+(1+u0*v0)^2*((d+1)*Heaviside(-m)-K0*d^2)), # Heaviside comes from P__2 = Heaviside*n1^2 term
  C = -AA*n0*d*d1*d2/3*(u0+v0)/(1+u0*v0),
  F = Gamma^2*d*P0/n0*(u0+v0)/(1+u0*v0)*(2*Gamma^2*(u0+v0)*(1+u0*v0)*(d+1-K0)*U1
      +C__1/C__0*(mu0/T0)^(2*m)*(   (d+1)*(u0+v0)^2*(1/d*delta(m,-1)+delta(m,1))
                                                   -(1+u0*v0)^2*((d-1)/d^2*delta(m,-1)+2*delta(m,1)))),
  G = -Gamma^3*(1+u0*v0)/n0*(Gamma^2*(u0+v0)*(1+u0*v0)*(d+1)*sigma_Q_delta/ee^2*P0^2/n0^2*((v0*(d+1-K0*u0^2)+u0*(d+1-K0))*(d*(u0+v0)^2/(1+u0*v0)^2+Thermo_sigma_Q_delta-K0*d/(d+1)))
    +d*(u0+v0)^2*(zeta_delta+2*eta_delta*(1-1/d)))
  }:
  coefficients := eval(coefficients, nondim_orders): # Apply nondim_orders
  if eval(m,nondim_orders)>0 then
    coefficients := eval(coefficients, mu0 = n0/2/C__1/T0^(d-1)):
  end if:
end if:

# Define KdV-Burgers eq
KdVB := -(A*D[2](n1)(X,t__1)+F*D[1](n1)(X,t__1)+B*n1(X,t__1)*D[1](n1)(X,t__1) +C*D[1,1,1](n1)(X,t__1) + G*D[1,1](n1)(X,t__1)):
# Don't add higher order terms to KdVB to get full (n1,u1,etc as well as n2,u2,etc
# terms), cleaner compat equations: these terms drop out automatically
# since we assumed u2,n2,etc were right moving waves at the correct
# phase speed
if adiabatic then
  0=(u0+v0)*KdVB-(1+u0*v0)^2*T1_corrections_delta/2*Gamma*C__0/C__1*sigma_Q_delta/ee^2*mu0^3/T0^2*(d+1)/n0*diff(Eval(KdVB,sigma_Q=0),X):
else
  0=KdVB:
end if:

eval['recurse'](%, coefficients):
convert(%,D):
value(%): # Now that we've applied the form of G, evaluate sigma_Q=0

compat_assume := %:

# Compare to cleaner equations
result_assume - compat_assume:
lhs(%)-rhs(%)=0:

eval['recurse'](%, {
  K0 = (d+1)/d*indicator(adiabatic or eval(m,nondim_orders)<0),
  v0 = (-u0*(d-1)/(d-u0^2)+sqrt(d)/Gamma^2/(d-u0^2)*sqrt(1+AA*Gamma^2*n0^2/P0/(d+1)*(d-u0^2)))*indicator(adiabatic)
          + (u0*(K0-(d+1))+1/Gamma*sqrt(K0*(d+1)/Gamma^2+AA*n0^2/P0*(d+1-K0*u0^2)))/(d+1-u0^2*K0)*indicator(not adiabatic)
}):
eval(%, nondim_orders): # Apply nondim_orders
eval(%, Gamma = 1/sqrt(1-u0^2)):

radnormal(%):
expand(%):
simplify(%):
CodeTools:-Test(%, 0=0, label="Check cleaner form of KdV (assuming right-moving)", quiet=true):

## Check relation between adiabatic and isothermal coefficients

temp := P1_corrections_delta: # save P1_corrections value
P1_corrections_delta := delta(m,-1): # unevaluate definition
coefficients_adi :=
[
  A = 2*Gamma^2*(u0+v0)/(1+u0*v0)*P0*(d+1)/n0*(v0*(d-u0^2)+u0*(d-1)),
  B = -Gamma^2*P0*(d+1)/n0^2*(u0+v0)/(1+u0*v0)*(d-1)/d*(3*d*(u0+v0)^2-(1+u0*v0)^2),
  C = -AA*n0*d*d1*d2/3*(u0+v0)/(1+u0*v0),
  F = Gamma^2*P0*(d+1)/n0*(u0+v0)/(1+u0*v0)*(2*U1*Gamma^2*(d-1)*(u0+v0)*(1+u0*v0) +P1_corrections_delta/d*C__1/C__0*(T0/mu0)^2*(d*(u0+v0)^2-Correction*(1+u0*v0)^2)),
  G = -d*Gamma*(1+u0*v0)/n0*(n0^2*AA^2/(1+u0*v0)*sigma_Q_delta/ee^2+Gamma^2*(u0+v0)^2*(zeta_delta+2*eta_delta*(1-1/d)))
]:
coefficients_adi := map(x->lhs(x)-rhs(x),%):
coefficients_adi := eval(%, v0 = (-u0*(d-1)/(d-u0^2)+sqrt(d)/Gamma^2/(d-u0^2)*sqrt(1+AA*Gamma^2*n0^2/P0/(d+1)*(d-u0^2)))):
P1_corrections_delta := temp: # restore P1_corrections value

temp := Thermo_sigma_Q_delta: # save Thermo_sigma_Q value
Thermo_sigma_Q_delta := Heaviside(-m): # unevaluate definition
coefficients_iso :=
[
  A = 2*Gamma^2*(u0+v0)/(1+u0*v0)*P0*d/n0*(v0*(d+1-u0^2*K0)+u0*(d+1-K0)),
  B = -Gamma^2*P0/n0^2/d*(u0+v0)/(1+u0*v0)*(d^2*(u0+v0)^2*(4*(d+1)-K0*(d+3))+(1+u0*v0)^2*((d+1)*Heaviside(-m)-K0*d^2)), # Heaviside comes from P__2 = Heaviside*n1^2 term
  C = -AA*n0*d*d1*d2/3*(u0+v0)/(1+u0*v0),
  F = Gamma^2*d*P0/n0*(u0+v0)/(1+u0*v0)*(2*Gamma^2*(u0+v0)*(1+u0*v0)*(d+1-K0)*U1
      +C__1/C__0*(mu0/T0)^(2*m)*(   (d+1)*(u0+v0)^2*(1/d*delta(m,-1)+delta(m,1))
                                                   -(1+u0*v0)^2*((d-1)/d^2*delta(m,-1)+2*delta(m,1)))),
  G = -Gamma^3*(1+u0*v0)/n0*(Gamma^2*(u0+v0)*(1+u0*v0)*(d+1)*sigma_Q_delta/ee^2*P0^2/n0^2*((v0*(d+1-K0*u0^2)+u0*(d+1-K0))*(d*(u0+v0)^2/(1+u0*v0)^2+Thermo_sigma_Q_delta-K0*d/(d+1)))
    +d*(u0+v0)^2*(zeta_delta+2*eta_delta*(1-1/d)))
]:
coefficients_iso := map(x->lhs(x)-rhs(x),%):
coefficients_iso := eval(%, v0 = (u0*(K0-(d+1))+1/Gamma*sqrt(K0*(d+1)/Gamma^2+AA*n0^2/P0*(d+1-K0*u0^2)))/(d+1-u0^2*K0)):
coefficients_iso := eval(%, K0 = (d+1)/d*Heaviside(-m)):
Thermo_sigma_Q_delta := temp: # restore Thermo_sigma_Q value

# Apply Dirac m=1 to G's sigma_Q terms
eval(coefficients_iso[5], sigma_Q_delta=0):
coefficients_iso[5]-%:
temp := eval(%, m=1):

# Apply Fermi m=-1 to G's eta/zeta (ie, all other) terms
eval(coefficients_iso[5], sigma_Q_delta=0):
eval(%, m=-1):
% + temp:
coefficients_iso := [op(1..4,coefficients_iso), %]:

coefficients_iso := eval(coefficients_iso, m=-1): # Apply Fermi m=-1 to all other coefficients

coefficients_adi := eval(coefficients_adi, m=-1): # Apply Fermi m=-1 (\mathcal{F} term doesn't match for m=1 Dirac)

# Compare
coefficients_adi - coefficients_iso:

eval(%, Correction = (d-1)/(d+1)):
eval(%, Gamma=1/sqrt(1-u0^2)):
radnormal(%):
expand(%):
simplify(%) assuming d>1, u0^2<1:
convert(%, set):

CodeTools:-Test(%, {0}, label="Check relation between adiabatic and isothermal coefficients", quiet=true):

# Verify cleaner form is equivalent (w/o assuming n__2,u__2,P__2 right moving waves at speed v0)

# Only consider third-order equation
pdes[2]:

# Combine equations assuming travelling waves
if adiabatic then
  DiracEq:=
  Gamma^2*AA*n0*d*diff(%[1],x) +diff(%[2],x)+u0*diff(%[2],t__0)
    -Gamma*((u0^2+d)*diff(%[3],t__0) + u0*(d+1)*diff(%[3],x)):

  pdes[2]:
  FermiTerms:=-(diff(%[2],x)+u0*diff(%[2],t__0))+Gamma*((u0^2+d)*diff(%[3],t__0)+u0*(d+1)*diff(%[3],x))
    +AA*d*n0^2/P0/(d+1)*diff(Gamma*u0*%[3]-%[2],x):

  diff(DiracEq,t__0) + u0*diff(DiracEq,x)
    +T1_corrections_delta*Gamma/2*C__0/C__1*sigma_Q_delta/ee^2*mu0^3/T0^2*(d+1)/n0*(diff(FermiTerms,x$2)
    +2*u0*diff(FermiTerms,x,t__0)+u0^2*diff(FermiTerms,t__0$2)):
else
  Gamma^2*d*(AA*n0*diff(%[1],x)+P0/n0*K0*(u0*diff(%[1],t__0)+diff(%[1],x)))-Gamma*d*(diff(%[2],t__0)+u0*diff(%[2],x)):
  DiracEq:=eval(%, K0 = (d+1)/d*Heaviside(-m)):

  pdes[2]:
  FermiTerms:=0:

  DiracEq:
end if:

# Insert first-order solutions
eval['recurse'](%, {
  K0 = (d+1)/d*indicator(adiabatic or eval(m,nondim_orders)<0),
  v0 = (-u0*(d-1)/(d-u0^2)+sqrt(d)/Gamma^2/(d-u0^2)*sqrt(1+AA*Gamma^2*n0^2/P0/(d+1)*(d-u0^2)))*indicator(adiabatic)
          + (u0*(K0-(d+1))+1/Gamma*sqrt(K0*(d+1)/Gamma^2+AA*n0^2/P0*(d+1-K0*u0^2)))/(d+1-u0^2*K0)*indicator(not adiabatic),
  n__1 = ((x,t__0,t__1) -> n1(x+v0*t__0,t__1)),
  P__1 = ((x,t__0,t__1) -> P0*(d+1)/d/n0*n1(x+v0*t__0,t__1)+P1_corrections_delta*P0*(C__1/C__0/d*(T0/mu0)^2)), # only applied for adiabatic since, for isothermal, P__1 substitution was already made
  u__1 = ((x,t__0,t__1) -> -1/n0/Gamma^2*(v0+u0)/(1+u0*v0)*n1(x+v0*t__0,t__1)+U1)}
):
result_gen := eval(%, nondim_orders): # Apply nondim_orders

# Replace argument with left-moving coordinate
v0*t__0+x=X:
eval['recurse'](%, {
  K0 = (d+1)/d*indicator(adiabatic or eval(m,nondim_orders)<0),
  v0 = (-u0*(d-1)/(d-u0^2)+sqrt(d)/Gamma^2/(d-u0^2)*sqrt(1+AA*Gamma^2*n0^2/P0/(d+1)*(d-u0^2)))*indicator(adiabatic)
          + (u0*(K0-(d+1))+1/Gamma*sqrt(K0*(d+1)/Gamma^2+AA*n0^2/P0*(d+1-K0*u0^2)))/(d+1-u0^2*K0)*indicator(not adiabatic)
}):
eval(%, nondim_orders): # Apply nondim_orders
result_gen := subs(%, result_gen):

## Cleaner form of KdV
# Define KdV-Burgers eq
KdVB := -(A*D[2](n1)(X,t__1)+F*D[1](n1)(X,t__1)+B*n1(X,t__1)*D[1](n1)(X,t__1) +C*D[1,1,1](n1)(X,t__1) + G*D[1,1](n1)(X,t__1)):
KdVB__deriv := diff(KdVB,X):
# Define for conventience
U2 := u__2(x,t__0,t__1):
# Define eqn for higher order terms
HOT := -Gamma^4*P0*d*(d+1-u0^2*K0)*(v0p*v0m*diff(U2,x$2)-(v0p+v0m)*diff(U2,x,t__0)+diff(U2,t__0$2)):
# Add higher order terms to KdVB to get full (n1,u1,etc as well as n2,u2,etc
# terms), cleaner compat equations
if adiabatic then
  diff(HOT,t__0)+u0*diff(HOT,x)-T1_corrections_delta/2*Gamma*C__0/C__1*sigma_Q_delta/ee^2*mu0^3/T0^2*(d+1)/n0*(diff(HOT,x$2)+2*u0*diff(HOT,x,t__0)+u0^2*diff(HOT,t__0$2))
    =(u0+v0)*diff(KdVB__deriv,X)-(1+u0*v0)^2*T1_corrections_delta/2*Gamma*C__0/C__1*sigma_Q_delta/ee^2*mu0^3/T0^2*(d+1)/n0*Eval(diff(KdVB__deriv,X$2),sigma_Q=0):
else
  HOT=KdVB__deriv:
end if:

eval['recurse'](%, coefficients):
convert(%,D):
value(%): # Now that we've applied the form of G, evaluate sigma_Q=0

compat_gen := %:

# Compare to cleaner equations
result_gen - compat_gen:
lhs(%)-rhs(%)=0:

# We need the definitions for both left and right moving waves
eval['recurse'](%, {
  K0 = (d+1)/d*indicator(adiabatic or eval(m,nondim_orders)<0),
  v0p = (-u0*(d-1)/(d-u0^2)+sqrt(d)/Gamma^2/(d-u0^2)*sqrt(1+AA*Gamma^2*n0^2/P0/(d+1)*(d-u0^2)))*indicator(adiabatic)
          + (u0*(K0-(d+1))+1/Gamma*sqrt(K0*(d+1)/Gamma^2+AA*n0^2/P0*(d+1-K0*u0^2)))/(d+1-u0^2*K0)*indicator(not adiabatic),
  v0m = (-u0*(d-1)/(d-u0^2)-sqrt(d)/Gamma^2/(d-u0^2)*sqrt(1+AA*Gamma^2*n0^2/P0/(d+1)*(d-u0^2)))*indicator(adiabatic)
          + (u0*(K0-(d+1))-1/Gamma*sqrt(K0*(d+1)/Gamma^2+AA*n0^2/P0*(d+1-K0*u0^2)))/(d+1-u0^2*K0)*indicator(not adiabatic)
}):

eval['recurse'](%, {
  K0 = (d+1)/d*indicator(adiabatic or eval(m,nondim_orders)<0),
  v0 = (-u0*(d-1)/(d-u0^2)+sqrt(d)/Gamma^2/(d-u0^2)*sqrt(1+AA*Gamma^2*n0^2/P0/(d+1)*(d-u0^2)))*indicator(adiabatic)
          + (u0*(K0-(d+1))+1/Gamma*sqrt(K0*(d+1)/Gamma^2+AA*n0^2/P0*(d+1-K0*u0^2)))/(d+1-u0^2*K0)*indicator(not adiabatic)
}):
eval(%, nondim_orders): # Apply nondim_orders
eval(%, Gamma = 1/sqrt(1-u0^2)):

radnormal(%):
expand(%):

simplify(%):

CodeTools:-Test(%, 0=0, label="Check cleaner form of KdV (w/o assuming right-moving)", quiet=true):

## Check diff eq for HOT in terms of left and right moving coordinates, chi_0^(+) and chi_0^(-)
if adiabatic then
  diff(HOT,t__0)+u0*diff(HOT,x)-T1_corrections_delta/2*Gamma*C__0/C__1*sigma_Q_delta/ee^2*mu0^3/T0^2*(d+1)/n0*(diff(HOT,x$2)+2*u0*diff(HOT,x,t__0)+u0^2*diff(HOT,t__0$2)):
else
  HOT:
end if:

result_HOT := %:

if adiabatic then
  Gamma^4*P0*d*(d+1-u0^2*K0)*(v0p-v0m)^2*diff(u__2(chi0p,chi0m,t__1),chi0p,chi0m):
  (u0+v0p)*diff(%,chi0p)+(u0+v0m)*diff(%,chi0m)
    -T1_corrections_delta/2*Gamma*C__0/C__1*sigma_Q_delta/ee^2*mu0^3/T0^2*(d+1)/n0*((1+u0*v0p)^2*diff(%,chi0p,chi0p)+2*(1+u0*v0p)*(1+u0*v0m)*diff(%,chi0p,chi0m)+(1+u0*v0m)^2*diff(%,chi0m,chi0m)):
else
  Gamma^4*P0*d*(d+1-u0^2*K0)*(v0p-v0m)^2*diff(u__2(chi0p,chi0m,t__1),chi0p,chi0m):
end if:

PDEtools:-dchange({chi0p=x+v0p*t__0,chi0m=x+v0m*t__0}, % , [x,t__0], params={v0m,v0p}):
cleaner_HOT := %:

# Compare to cleaner equations
result_HOT - cleaner_HOT:

# We need the definitions for both left and right moving waves
eval['recurse'](%, {
  K0 = (d+1)/d*Heaviside(-m),
  v0p = (-u0*(d-1)/(d-u0^2)+sqrt(d)/Gamma^2/(d-u0^2)*sqrt(1+AA*Gamma^2*n0^2/P0/(d+1)*(d-u0^2)))*indicator(adiabatic)
          + (u0*(K0-(d+1))+1/Gamma*sqrt(K0*(d+1)/Gamma^2+AA*n0^2/P0*(d+1-K0*u0^2)))/(d+1-u0^2*K0)*indicator(not adiabatic),
  v0m = (-u0*(d-1)/(d-u0^2)-sqrt(d)/Gamma^2/(d-u0^2)*sqrt(1+AA*Gamma^2*n0^2/P0/(d+1)*(d-u0^2)))*indicator(adiabatic)
          + (u0*(K0-(d+1))-1/Gamma*sqrt(K0*(d+1)/Gamma^2+AA*n0^2/P0*(d+1-K0*u0^2)))/(d+1-u0^2*K0)*indicator(not adiabatic)
}):

eval['recurse'](%, {
  K0 = (d+1)/d*Heaviside(-m),
  v0 = (-u0*(d-1)/(d-u0^2)+sqrt(d)/Gamma^2/(d-u0^2)*sqrt(1+AA*Gamma^2*n0^2/P0/(d+1)*(d-u0^2)))*indicator(adiabatic)
          + (u0*(K0-(d+1))+1/Gamma*sqrt(K0*(d+1)/Gamma^2+AA*n0^2/P0*(d+1-K0*u0^2)))/(d+1-u0^2*K0)*indicator(not adiabatic)
}):
eval(%, nondim_orders): # Apply nondim_orders
eval(%, Gamma = 1/sqrt(1-u0^2)):

radnormal(%):
expand(%):
CodeTools:-Test(%, 0, label="Check diff eq for HOT in terms of left and right moving coordinates", quiet=true):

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
#sol := 3*v*A/B*sech(sqrt(v*A/C)/2*(X - (v+F/A)*t__1))^2:
#coefficients := eval(coefficients, {sigma_Q=0,eta=0,zeta=0}):

# Dissipative
# Plus
sol := 3*G^2/25/B/C*(sech(-G/C/10*X+(F*G/10/C/A+3*G^3/125/A/C^2)*t__1)^2-2*tanh(-G/C/10*X+(F*G/10/C/A+3*G^3/125/A/C^2)*t__1)+2):
## Minus
#sol := 3*G^2/25/B/C*(sech(-G/C/10*X+(F*G/10/C/A-3*G^3/125/A/C^2)*t__1)^2-2*tanh(-G/C/10*X+(F*G/10/C/A-3*G^3/125/A/C^2)*t__1)-2):

# Apply coefficients
sol := eval['recurse'](sol, coefficients):


## Specify numerical values of order-1, nondim variables (denoted by primes in paper); here, l__ee = hbar = v__F = k__B = 1

# Define values of independent variables we can choose
nondim_vars :=
{
  d = 2,
  epsilon_var = 0.01,
  T0 = 1.243,
  n0 = 1.0,
  d1 = 0.95,
  d2 = 0.95,
  kappa=66.5, # dielectric constant (dimensioneless)
#  u0 = 0,
  u0 = sqrt((K0/(d+1)+AA*n0^2/P0/(d+1))/(1+AA*n0^2/P0/(d+1))), # This gives v0=0
  U1 = 0
}:
nondim_vars := eval(%, K0 = (d+1)/d*indicator(adiabatic or eval(m,nondim_orders)<0)):

# Define values of independent variable set by nature; note: T0__cutoff is dependent on
# epsilon_var since T0__cutoff is a real, non-order-1, dimensionful quantity; to nondimensionalize, we use the same procedure as nondimensionalizting the temperature T0 (see paper)
{
  T0__cutoff = 131/epsilon_var^(1/4), # Temperature cutoff T0__cutoff = 10^4 kelvin = 131 hbar v__F / l__ee / k__B
  cc = 300, # speed of light c = 300 v_F
  alpha0 = 1 # bare coupling constant for graphene
}:
eval(%, nondim_vars):
nondim_vars := nondim_vars union %: # Append to list of nondim_vars

# Calculate values of dependent variables; note: sigma_Q is a another
# dimensionless parameter, so we needed to choose its relation to epsilon_var
# (see paper for discussion)
{
  alpha = 4/(4/alpha0+ln(T0__cutoff/T0)), # renormalized (screened) electromagnetic coupling
  P0 = T0^3*3*Zeta(3)/Pi,
  mu0 = Pi*n0/4/ln(2)/T0,
  Gamma = 1/sqrt(1-u0^2),
  sigma_Q = ee^2*0.76/32/Pi*ln(T0__cutoff/T0)^2*epsilon_var^(-1/2), # https://doi.org/10.1103/PhysRevB.78.085416
  zeta = 0, # Ignore these
  eta = 0 # Ignore these
}:
eval(%, nondim_vars):
nondim_vars := nondim_vars union %: # Append to list of nondim_vars

# Calculate variables of common groupings
{
  AA=alpha*cc*d1*d2/kappa/(d1+d2)
}:
eval(%, nondim_vars):
nondim_vars := nondim_vars union %: # Append to list of nondim_vars

# Calculate speed (of soliton or background flow, depending on whether we chose v0=0 or u0=0)
{
  v0 = (-u0*(d-1)/(d-u0^2)+sqrt(d)/Gamma^2/(d-u0^2)*sqrt(1+AA*Gamma^2*n0^2/P0/(d+1)*(d-u0^2)))*indicator(adiabatic)
          + (u0*(K0-(d+1))+1/Gamma*sqrt(K0*(d+1)/Gamma^2+AA*n0^2/P0*(d+1-K0*u0^2)))/(-u0^2*K0+d+1)*indicator(not adiabatic)
}:
eval(%, K0 = (d+1)/d*indicator(adiabatic or eval(m,nondim_orders)<0)):
eval(%, nondim_vars):
nondim_vars := nondim_vars union %: # Append to list of nondim_vars

## Calculate values of coefficients and quantities of interest
# Display -G to match notation in paper
{A_ = A, B_ = B, C_ = C, F_ = F, G_ = -G, u0_=u0, v0_ = v0, AA_ = AA, d1_= d1, n0_=n0,
T0_ = T0, P0_ = P0, mu0_ = mu0, sigma_Q_/ee_^2 = sigma_Q/ee^2, G_/sqrt(B_*C_) = G/sqrt(B*C), alpha_ = alpha, T0__cutoff_ = T0__cutoff}:

eval(%, coefficients):
eval(%, K0 = (d+1)/d*indicator(adiabatic or eval(m,nondim_orders)<0)):

eval['recurse'](%, {
  C__0 = 8*surfNsphere__dMinus1/(2*Pi)*(1/(2*(d+1)*d)),
  C__1 = 8*surfNsphere__dMinus1/(2*Pi)*(Pi^2/12),
  C__2 = 8*surfNsphere__dMinus1/(2*Pi)*(7*Pi^4/720),
  surfNsphere__dMinus1 = 2*Pi^(d/2)/GAMMA(d/2)
}):
eval['recurse'](%, nondim_vars): # give nondimensional, order-1 results

#print(%):
#print(evalf(%)):


## Specify values of dimesionful variables
{
  d = d,
  epsilon_var = epsilon_var,
  T0 = T0/k__B*hbar*v__F/l__ee*epsilon_var^(q/2-p/2+abs(m)/2+eta_order/2-sigma_Q_order/2),
  n0 = n0/l__ee^d*epsilon_var^(q*d/2-p*d/2+m*(d+1)/4+abs(m)*(d+1)/4+eta_order*d/2-sigma_Q_order*d/2),
  d1 = d1*l__ee*epsilon_var^(-1/2-q*(d+1)/2+p*(d-1)/2-m*(d+1)/4-abs(m)*(d+1)/4-eta_order*(d-1)/2+sigma_Q_order*(d+1)/2),
  d2 = d2*l__ee*epsilon_var^(-1/2-q*(d+1)/2+p*(d-1)/2-m*(d+1)/4-abs(m)*(d+1)/4-eta_order*(d-1)/2+sigma_Q_order*(d+1)/2),
  kappa=kappa,
  u0 = u0*v__F,
  U1 = U1*v__F*epsilon_var,
  T0__cutoff = T0__cutoff/k__B*hbar*v__F/l__ee*epsilon_var^(q/2-p/2+abs(m)/2+eta_order/2-sigma_Q_order/2),
  cc = cc*v__F,
  alpha0 = alpha0,
  alpha = alpha,
  P0 = P0*hbar*v__F/l__ee^(d+1)*epsilon_var^(q*(d+1)/2-p*(d+1)/2+m*(d+1)/4+abs(m)*(d+1)/4+eta_order*(d+1)/2-sigma_Q_order*(d+1)/2),
  mu0 = mu0*hbar*v__F/l__ee*epsilon_var^(q/2-p/2+m/2+abs(m)/2+eta_order/2-sigma_Q_order/2),
  Gamma = Gamma,
  sigma_Q = sigma_Q/hbar*epsilon_var^(sigma_Q_order),
  zeta = zeta*hbar/l__ee^d*epsilon_var^(zeta_order),
  eta = eta*hbar/l__ee^d*epsilon_var^(eta_order),
  AA = AA*hbar*v__F*l__ee*epsilon_var^(q*(-d+1)/2+p*(d-1)/2-m*(d+1)/4-abs(m)*(d+1)/4-eta_order*(d-1)/2+sigma_Q_order*(d-1)/2),
  v0 = v0*v__F,
  xi = l__ee/epsilon_var^(1+q*(d+1)/2-p*(d-1)/2+m*(d+1)/4+abs(m)*(d+1)/4+eta_order*(d-1)/2-sigma_Q_order*(d+1)/2) # characteristic length, inverse of partial_x
}:
dim_vars := map(x->lhs(x) = eval(rhs(x), nondim_vars), %):

## Display variables in units of (meters, seconds, kilograms, kelvin)
physical_units := {
  l__ee = 1e-7, # electron-electron mean-free path 100 nm = 1e-7 m
  v__F = 1e6, # Fermi velocity 1e8 m / s
  k__B = 1.38e-23, # Boltzmann constant 1.4e-19 kg m^2 / s^2 / K
  hbar = 1.05e-34 # Planck's constant 6.6e-30 cm^2 kg / s
}:

#eval(dim_vars, physical_units): # express answers in terms of (m, s, kg, K)
#print(%):
#print(evalf(%)):

## Convert nondim, order-1 vars to dimensionful, non-order-1 vars
nondim_to_dim := {
  d = d,
  epsilon_var = epsilon_var,
  T0 = T0__dim*k__B/hbar/v__F*l__ee/epsilon_var^(q/2-p/2+abs(m)/2+eta_order/2-sigma_Q_order/2),
  n0 = n0__dim*l__ee^d/epsilon_var^(q*d/2-p*d/2+m*(d+1)/4+abs(m)*(d+1)/4+eta_order*d/2-sigma_Q_order*d/2),
  d1 = d1__dim/l__ee/epsilon_var^(-1/2-q*(d+1)/2+p*(d-1)/2-m*(d+1)/4-abs(m)*(d+1)/4-eta_order*(d-1)/2+sigma_Q_order*(d+1)/2),
  d2 = d2__dim/l__ee/epsilon_var^(-1/2-q*(d+1)/2+p*(d-1)/2-m*(d+1)/4-abs(m)*(d+1)/4-eta_order*(d-1)/2+sigma_Q_order*(d+1)/2),
  kappa=kappa,
  u0 = u0__dim/v__F,
  U1 = U1__dim/v__F/epsilon_var,
  T0__cutoff = T0__cutoff__dim*k__B/hbar/v__F*l__ee/epsilon_var^(q/2-p/2+abs(m)/2+eta_order/2-sigma_Q_order/2),
  cc = cc__dim/v__F,
  alpha0 = alpha0,
  alpha = alpha,
  P0 = P0__dim/hbar/v__F*l__ee^(d+1)/epsilon_var^(q*(d+1)/2-p*(d+1)/2+m*(d+1)/4+abs(m)*(d+1)/4+eta_order*(d+1)/2-sigma_Q_order*(d+1)/2),
  mu0 = mu0__dim/hbar/v__F*l__ee/epsilon_var^(q/2-p/2+m/2+abs(m)/2+eta_order/2-sigma_Q_order/2),
  Gamma = Gamma,
  sigma_Q = sigma_Q__dim*hbar/epsilon_var^(sigma_Q_order),
  zeta = zeta__dim/hbar*l__ee^d/epsilon_var^(zeta_order),
  eta = eta__dim/hbar*l__ee^d/epsilon_var^(eta_order),
  AA=AA__dim/hbar/v__F/l__ee/epsilon_var^(q*(-d+1)/2+p*(d-1)/2-m*(d+1)/4-abs(m)*(d+1)/4-eta_order*(d-1)/2+sigma_Q_order*(d-1)/2),
  v0 = v0__dim/v__F,
  xi__dim = l__ee/epsilon_var^(1+q*(d+1)/2-p*(d-1)/2+m*(d+1)/4+abs(m)*(d+1)/4+eta_order*(d-1)/2-sigma_Q_order*(d+1)/2) # characteristic length, inverse of partial_x
}:
nondim_to_dim := eval(nondim_to_dim, nondim_orders): # Apply nondim_orders

## Calculate observables (there is still a free, order-1 parameter $c1$); use total $u_0' = u_0 + eps*U1$ and
# $P_0' = P_0 + eps*Theta*(T0/mu)^2...$ (see writeup)
{width = sqrt(12*C/B/c1)*xi__dim, speed = v0*v__F - epsilon_var*v__F*(c1*B/3/A),
v0 = (-u0*(d-1)/(d-u0^2)+sqrt(d)/Gamma^2/(d-u0^2)*sqrt(1+AA*Gamma^2*n0^2/P0/(d+1)*(d-u0^2)))*indicator(adiabatic)
    + (u0*(K0-(d+1))+1/Gamma*sqrt(K0*(d+1)/Gamma^2+AA*n0^2/P0*(d+1-K0*u0^2)))/(d+1-u0^2*K0)*indicator(not adiabatic)
}:
eval(%, K0 = (d+1)/d*indicator(adiabatic or eval(m,nondim_orders)<0)):
eval(%, nondim_vars):

# As long as p or q is 0, then decay G is non-zero and decay_time is finite
if eval(p,nondim_orders) = 0 or eval(q,nondim_orders) = 0 then
  % union {decay_time = 1/epsilon_var*45/4*A*C/G/B/c1*xi__dim/v__F}:
end if:

# Write observables in terms of amplitude
eval(%, c1 = amplitude/n0_*n0/epsilon_var):

eval(%, coefficients):
eval(%, nondim_to_dim): # convert to dimensionful, non-order-1 results
#eval(%, nondim_vars): # eval any remaining nondim quantities like $d$ or $kappa$
#eval(%, physical_units): # express answers in terms of (m, s, kg, K)
eval(%) assuming AA__dim>0,P0__dim>0,d1__dim>0,d2__dim>0,epsilon_var>0,d::integer,d>0:

# Simplify the epsilon_var powers
frontend(simplify, [%], [{`+`,`*`},{epsilon_var}]) assuming epsilon_var>0,d>0,d::integer:

#print(%):

# Verify solution
eval(KdVB,n1 = unapply(sol,X,t__1)):
eval(%, coefficients):
eval(%, K0 = (d+1)/d*indicator(adiabatic or eval(m,nondim_orders)<0)):
eval(%, nondim_orders): # Apply nondim_orders
verify(%,0,simplify):
CodeTools:-Test(%, true, label="Verify Soliton Solution", quiet=true):

# Show soliton
print(`Soliton Solution`):
print(sol):
