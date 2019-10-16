#!/home/tzdyrski/bin/maple -q
#
# Various work for comparing our maple results to the existing literature
#
# Written for Maple 2018
# Thomas Zdyrski (tzdyrski@ucsd.edu)
# 15 January 2019

#############

### Test electrostatic derivation for two regions completely filled with dielectric
# Note: dI,dIV>0 and region I is 0<z<dI while region IV is -dIV<z<0

## Check Fourier solution
laplace := {
  -k^2*phiFourierI(z) + diff(phiFourierI(z),z$2)=0,
  -k^2*phiFourierIV(z) + diff(phiFourierIV(z),z$2)=0
}:
BCs := {
  phiFourierI(dI)=0,phiFourierIV(-dIV)=0,
  phiFourierI(0)=phiFourierIV(0),
  kappaI*D(phiFourierI)(0)-kappaIV*D(phiFourierIV)(0)=-4*Pi*n
}:
sols := {
  phiFourierI = (z -> 4*Pi*n/k/(kappaI*coth(k*dI)+kappaIV*coth(k*dIV))*(cosh(k*z)-coth(k*dI)*sinh(k*z))),
  phiFourierIV = (z -> 4*Pi*n/k/(kappaI*coth(k*dI)+kappaIV*coth(k*dIV))*(cosh(k*z)+coth(k*dIV)*sinh(k*z)))
}:

eval(laplace union BCs, sols):
map(x -> lhs(x)-rhs(x), %):
simplify(%):

CodeTools:-Test(%,{0}):

# Check Taylor expansion
eval(phiFourierI(0),sols):
result := convert(taylor(%, k=0,4),polynom):
cleaner := 4*Pi*n*dI*dIV/(dIV*kappaI+dI*kappaIV)*(1-k^2*dI*dIV/3*(kappaI*dI+kappaIV*dIV)/(kappaI*dIV+kappaIV*dI)):

result-cleaner:
simplify(%):
CodeTools:-Test(%,0):

# Check Taylor expansion for kappaI=kappaIV=kappa
cleanerKappa := 4*Pi*n*dI*dIV/kappa/(dIV+dI)*(1-k^2*dI*dIV/3):

cleaner-cleanerKappa:
eval(%, {kappaI=kappa,kappaIV=kappa}):
simplify(%):
CodeTools:-Test(%,0):


### Test electrostatic derivation for four regions, two (I and IV) completely filled with dielectric
# Note: dI,dII,dIII,dIV>0 and region I is dII<z<dI, region II is 0<z<dII, region III is -dIII<z<0, and region IV is -dIV<z<-dIII

## Check Fourier solution
laplace := {
  -k^2*phiFourierI(z) + diff(phiFourierI(z),z$2)=0,
  -k^2*phiFourierII(z) + diff(phiFourierII(z),z$2)=0,
  -k^2*phiFourierIII(z) + diff(phiFourierIII(z),z$2)=0,
  -k^2*phiFourierIV(z) + diff(phiFourierIV(z),z$2)=0
}:
BCs := {
  phiFourierI(dI)=0,phiFourierIV(-dIV)=0,
  phiFourierII(0)=phiFourierIII(0),phiFourierI(dII)=phiFourierII(dII),phiFourierIII(-dIII)=phiFourierIV(-dIII),
  kappaI*D(phiFourierI)(dII)=D(phiFourierII)(dII),
  D(phiFourierIII)(-dIII)=kappaIV*D(phiFourierIV)(-dIII),
  D(phiFourierII)(0)-D(phiFourierIII)(0)=-4*Pi*n
}:

phiFunc := ((dGate,dDiel,kappa) -> (coth(k*dGate)*tanh(k*dDiel)*(kappa-1)+1-kappa*tanh(k*dDiel)^2)/
  (tanh(k*dDiel)*(kappa-1)+coth(k*dGate)*(tanh(k*dDiel)^2-kappa))):
sols := {
  phiFourierI = (z -> 4*Pi*n/k*phiFunc(dI,dII,kappaI)*phiFunc(-dIV,-dIII,kappaIV)/(phiFunc(dI,dII,kappaI)-phiFunc(-dIV,-dIII,kappaIV))*(1+tanh(k*dII)/phiFunc(dI,dII,kappaI))/(1-tanh(k*dII)/tanh(k*dI))*
    (cosh(k*z)-sinh(k*z)/tanh(k*dI))),
  phiFourierII = (z -> 4*Pi*n/k*phiFunc(dI,dII,kappaI)*phiFunc(-dIV,-dIII,kappaIV)/(phiFunc(dI,dII,kappaI)-phiFunc(-dIV,-dIII,kappaIV))*
    (cosh(k*z)+sinh(k*z)/phiFunc(dI,dII,kappaI))),
  phiFourierIII = (z -> 4*Pi*n/k*phiFunc(dI,dII,kappaI)*phiFunc(-dIV,-dIII,kappaIV)/(phiFunc(dI,dII,kappaI)-phiFunc(-dIV,-dIII,kappaIV))*
    (cosh(k*z)+sinh(k*z)/phiFunc(-dIV,-dIII,kappaIV))),
  phiFourierIV = (z -> 4*Pi*n/k*phiFunc(dI,dII,kappaI)*phiFunc(-dIV,-dIII,kappaIV)/(phiFunc(dI,dII,kappaI)-phiFunc(-dIV,-dIII,kappaIV))*(1+tanh(-k*dIII)/phiFunc(-dIV,-dIII,kappaIV))/(1-tanh(-k*dIII)/tanh(-k*dIV))*
    (cosh(k*z)-sinh(k*z)/tanh(-k*dIV)))
}:

eval(laplace union BCs, sols):
map(x -> lhs(x)-rhs(x), %):
simplify(%):

CodeTools:-Test(%,{0}):

# Check Taylor expansion
eval(phiFourierII(0),sols):
result := convert(taylor(%, k=0,3),polynom):
cleaner := -4*Pi*n*(dII*(1-kappaI)-dI)*(dIII*(1-kappaIV)-dIV)/(kappaIV*(dII*(1-kappaI)-dI)+kappaI*(dIII*(1-kappaIV)-dIV)):

result-cleaner:
simplify(%):

CodeTools:-Test(%,0):

# Check Taylor expansion for kappaI=kappaIV=kappa
cleanerKappa := -4*Pi*n*(dII*(1-kappaI)-dI)*(dIII*(1-kappaIV)-dIV)/(kappaIV*(dII*(1-kappaI)-dI)+kappaI*(dIII*(1-kappaIV)-dIV)):

cleaner-cleanerKappa:
eval(%, {kappaI=kappa,kappaIV=kappa}):
simplify(%):

CodeTools:-Test(%,0):

#############

### Check Thermo expansion

# Define a Kronecker delta function
# Source: https://stackoverflow.com/questions/15389034/is-there-a-kronecker-symbol-in-maple
delta := (m,n)-> `if`(evalb(m < n)::truefalse, # check if the two inputs can be compared
  `if`(m=n,1,0), # if they can be compared, check for equality
  'procname'(m,n)): # otherwise, return delta(m,n)

## Fermi Regime abs(mu) >> T

# Expansion of P(mu,T) and n(mu,T) in terms of mu0, mu1, T0, T1, etc
FermiExpansion := {
  P0 = abs(mu0)^(d+1)*C__0,
  n0 = abs(mu0)^d*signum(mu0)*C__0*(d+1),
  P1 = P0*(mu1/mu0*(d+1) + C__1/C__0*(T0/mu0)^2*delta(m,-1)),
  n1 = n0*(mu1/mu0*(d) + C__1/C__0*(d-1)/(d+1)*(T0/mu0)^2*delta(m,-1)),
  P2 = P0*(mu2/mu0*(d+1) + mu1^2/mu0^2*(d+1)*d/2 + C__1/C__0*(2*T1/T0 + (d-1)*mu1/mu0)*(T0/mu0)^2*delta(m,-1) + C__2/C__0*(T0/mu0)^4*delta(m,-1) + C__1/C__0*(T0/mu0)^2*delta(m,-2)),
  n2 = n0*(mu2/mu0*(d) + mu1^2/mu0^2*(d)*(d-1)/2 + C__1/C__0*(d-1)/(d+1)*(2*T1/T0 + (d-2)*mu1/mu0)*(T0/mu0)^2*delta(m,-1) + C__2/C__0*(d-3)/(d+1)*(T0/mu0)^4*delta(m,-1) + C__1/C__0*(d-1)/(d+1)*(T0/mu0)^2*delta(m,-2))
}:

# Verify expansion of P(mu,T) and n(mu,T) in terms of mu0, mu1, T0, T1, etc
{P = abs(mu)^(d+1)*(C__0+epsilon^(-m)*C__1*(T/mu)^2+epsilon^(-2*m)*C__2*(T/mu)^4+epsilon^(-3*m)*C__3*(T/mu)^6)}:
% union {n = diff(rhs(%[1]), mu)} assuming mu <> 0, mu::real:

convert(%, signum) assuming mu::real:

eval(%, {
  signum(mu) = signum(mu0), # abs(mu) > abs(epsilon*mu1+epsilon^2*mu2), so simplify this first
  P = P0 + epsilon*P1 + epsilon^2*P2,
  n = n0 + epsilon*n1 + epsilon^2*n2,
  mu = mu0 + epsilon*mu1 + epsilon^2*mu2,
  T = T0 + epsilon*T1 + epsilon^2*T2
}):

eval['recurse'](%, FermiExpansion):

eval(%, m=-1):
map(x->lhs(x)-rhs(x),%):
expand(%):
map(taylor, %, epsilon=0, 3):
map(convert, %, polynom):
convert(%, signum):
simplify(%) assuming mu0::real, d::integer:
convert(%, signum):

CodeTools:-Test(%,{0}):

# Test inversion of expansion, mu(n,P) and T(n,P)
{
  mu0 = (abs(n0)/abs(C__0)/(d+1))^(1/d)*signum(n0/C__0),
  T0 = abs(mu0)*sqrt(C__0/C__1*(P1/P0*d-n1/n0*(d+1)))*delta(m,-1) +abs(mu0)*sqrt(C__0/C__1*(P2/P0*d-n2/n0*(d+1)-n1^2/n0^2*(d+1)/d/2))*delta(m,-2),
  mu1 = mu0*(n1/n0/d*(1+delta(m,-1)*(d-1)) - P1/P0*(d-1)/(d+1)*delta(m,-1)),
  T1 = T0*(-(d-1)*mu1/mu0+d/2*C__0/C__1*(mu0/T0)^2*(P2/P0-n2/n0*(d+1)/d-mu1^2/mu0^2*(d+1)/2-3/d*C__2/C__0*(T0/mu0)^4))*delta(m,-1)+T1*delta(m,-2),
  mu2 = mu0/d*(n2/n0 - mu1^2/mu0^2*d*(d-1)/2 - C__1/C__0*(d-1)/(d+1)*(2*T1/T0 + (d-2)*mu1/mu0)*(T0/mu0)^2*delta(m,-1) - C__2/C__0*(d-3)/(d+1)*(T0/mu0)^4*delta(m,-1) - C__1/C__0*(d-1)/(d+1)*(T0/mu0)^2*delta(m,-2))
}:

eval['recurse'](%, FermiExpansion):

eval(%, m=-1): # Valid for m<0 integer
map(x->lhs(x)-rhs(x),%):
expand(%):
convert(%, signum):
simplify(%) assuming mu0::real, d::integer, d>0, T0::positive:
convert(%, signum):

CodeTools:-Test(%,{0}):

# Test partial inversion of expansion, mu(n,T) and P(n,T): note: this also applies to adiabatic case
{
  mu0 = (abs(n0)/abs(C__0)/(d+1))^(1/d)*signum(n0*C__0),
  P0 = (abs(n0)/(d+1))^((d+1)/d)/abs(C__0)^(1/d)*signum(C__0)
}:

eval['recurse'](%, FermiExpansion):

eval(%, m=-1): # Valid for m<0 integer
map(x->lhs(x)-rhs(x),%):
expand(%):
convert(%, signum):
simplify(%) assuming mu0::real, d::integer, d>0, T0::positive, C__0::real:
convert(%, signum):

CodeTools:-Test(%,{0}):

# Verify expansion of P(n) for isothermal (dT = 0) case
{
  mu0 = (abs(n0)/abs(C__0)/(d+1))^(1/d)*signum(n0/C__0),
  mu0 = P0/n0*(d+1),
  mu1 = mu0/d*(n1/n0 - C__1/C__0*(d-1)/(d+1)*(T0/mu0)^2*delta(m,-1)),
  mu2 = mu0/d*(n2/n0 - mu1^2/mu0^2*(d)*(d-1)/2 - C__1/C__0*(d-1)/(d+1)*(d-2)*mu1/mu0*(T0/mu0)^2*delta(m,-1) - C__2/C__0*(d-3)/(d+1)*(T0/mu0)^4*delta(m,-1) - C__1/C__0*(d-1)/(d+1)*(T0/mu0)^2*delta(m,-2)),
  P0 = abs(n0)^(1+1/d)/(d+1)^(1+1/d)/abs(C__0)^(1/d)*signum(C__0),
  P1 = P0*(n1/n0*(d+1)/d + C__1/C__0/d*(T0/mu0)^2*delta(m,-1)),
  P2 = P0*(n2/n0*(d+1)/d + n1^2/n0^2*(d+1)/2/d^2 + C__1/C__0*(d-1)/d^2*(T0/mu0)^2*(n1/n0 - 3/2*C__1/C__0*(d-1)/(d+1)*(T0/mu0)^2)*delta(m,-1) + 3*C__2/C__0/d*(T0/mu0)^4*delta(m,-1) + 1/d*C__1/C__0*(T0/mu0)^2*delta(m,-2))
}:

eval['recurse'](%, FermiExpansion):

eval(%, {T1=0,T2=0}): # Isothermal implies dynamic temperature T1=0, T2=0

eval(%, m=-1):
map(x->lhs(x)-rhs(x),%):
expand(%):
convert(%, signum):
combine(%, powers):
simplify(%) assuming mu0::real, d::integer, d>0:
convert(%, signum):

CodeTools:-Test(%,{0}):

## Dirac Regime abs(mu) << T

# Expansion of P(mu,T) and n(mu,T) in terms of mu0, mu1, T0, T1, etc
DiracExpansion := {
  P0 = T0^(d+1)*C__0,
  n0 = 2*T0^(d-1)*mu0*C__1,
  P1 = P0*(T1/T0*(d+1) + C__1/C__0*(mu0/T0)^2*delta(m,1)),
  n1 = n0*(mu1/mu0 + T1/T0*(d-1) + 2*C__2/C__1*(mu0/T0)^2*delta(m,1)),
  P2 = P0*(T2/T0*(d+1) + T1^2/T0^2*(d+1)*d/2 + C__1/C__0*(2*mu1/mu0 + (d-1)*T1/T0)*(mu0/T0)^2*delta(m,1) + C__2/C__0*(mu0/T0)^4*delta(m,1) + C__1/C__0*(mu0/T0)^2*delta(m,2)),
  n2 = n0*(mu2/mu0 + T2/T0*(d-1) + T1^2/T0^2*(d-1)*(d-2)/2 + mu1/mu0*T1/T0*(d-1) + 2*C__2/C__1*(3*mu1/mu0 + (d-3)*T1/T0)*(mu0/T0)^2*delta(m,1) + 3*C__3/C__1*(mu0/T0)^4*delta(m,1) + 2*C__2/C__1*(mu0/T0)^2*delta(m,2))
}:

# Verify expansion of P(mu,T) and n(mu,T) in terms of mu0, mu1, T0, T1, etc
{P = T^(d+1)*(C__0+epsilon^m*C__1*(mu/T)^2+epsilon^(2*m)*C__2*(mu/T)^4+epsilon^(3*m)*C__3*(mu/T)^6)}:
% union {n = diff(rhs(%[1]), mu)/epsilon^(m)}:

eval(%, {
  P = P0 + epsilon*P1 + epsilon^2*P2,
  n = n0 + epsilon*n1 + epsilon^2*n2,
  mu = mu0 + epsilon*mu1 + epsilon^2*mu2,
  T = T0 + epsilon*T1 + epsilon^2*T2
}):

eval['recurse'](%, DiracExpansion):

eval(%, m=1): # Valid for m>0 integer
map(x->lhs(x)-rhs(x),%):
expand(%):
map(taylor, %, epsilon=0, 3):
map(convert, %, polynom):
convert(%, signum):
simplify(%) assuming d::integer:
convert(%, signum):

CodeTools:-Test(%,{0}):

# Test inversion of expansion, mu(n,P) and T(n,P)
{
  T0 = (P0/C__0)^(1/(d+1)),
  mu0 = n0/2/C__1/T0^(d-1),
  T1 = T0/(d+1)*(P1/P0-C__1/C__0*(mu0/T0)^2*delta(m,1)),
  mu1 = mu0*(n1/n0 - P1/P0*(d-1)/(d+1) + (mu0/T0)^2*(C__1/C__0*(d-1)/(d+1)-2*C__2/C__1)*delta(m,1))
}:

eval['recurse'](%, DiracExpansion):

eval(%, m=1):
map(x->lhs(x)-rhs(x),%):
expand(%):
convert(%, signum):
simplify(%) assuming mu0::real, d::integer, d>0, T0::positive:
convert(%, signum):

CodeTools:-Test(%,{0}):

# Test partial inversion of expansion, mu(n,T) and P(n,T): note: this also applies to adiabatic case
{
  P0 = T0^(d+1)*C__0,
  mu0 = n0/2/C__1/T0^(d-1)
}:

eval['recurse'](%, DiracExpansion):

eval(%, m=-1): # Valid for m<0 integer
map(x->lhs(x)-rhs(x),%):
expand(%):
convert(%, signum):
simplify(%) assuming mu0::real, d::integer, d>0, T0::positive, C__0::real:
convert(%, signum):

CodeTools:-Test(%,{0}):

# Verify expansion of P(n) for isothermal (dT = 0) case
{
  mu0 = n0/2/C__1/T0^(d-1),
  mu1 = mu0*(n1/n0 - 2*C__2/C__1*(mu0/T0)^2*delta(m,1)),
  mu2 = mu0*(n2/n0 - 2*C__2/C__1*3*mu1/mu0*(mu0/T0)^2*delta(m,1) - 3*C__3/C__1*(mu0/T0)^4*delta(m,1) - 2*C__2/C__1*(mu0/T0)^2*delta(m,2)),
  P0 = P0,
  P1 = P0*(C__1/C__0*(mu0/T0)^2*delta(m,1)),
  P2 = P0*(2*n1/n0*C__1/C__0*(mu0/T0)^2*delta(m,1) - 3*C__2/C__0*(mu0/T0)^4*delta(m,1) + C__1/C__0*(mu0/T0)^2*delta(m,2))
}:

eval['recurse'](%, DiracExpansion):

eval(%, {T1=0,T2=0}): # Isothermal implies dynamic temperature T1=0, T2=0

eval(%, m=1):
map(x->lhs(x)-rhs(x),%):
expand(%):
convert(%, signum):
combine(%, powers):
simplify(%) assuming T0::positive, d::integer, d>0:
convert(%, signum):

CodeTools:-Test(%,{0}):

#############

### Verify that \mathcal{F} terms can be absorbed by redefinitions of u_0 and P_0 for adiabatic

Fermi := 1:

coefficients:=
{
A = 2*(u0+v0)*Gamma^2*(d+1)*P0/n0/(1+u0*v0)*(v0*(d-u0^2)+u0*(d-1)),
B = Gamma^2*P0*(d+1)/n0^2*(u0+v0)/(1+u0*v0)*(d-1)/d*((1+u0*v0)^2-3*d*(u0+v0)^2),
C = -1/3*AA*d*d1*d2*n0*(u0+v0)/(1+u0*v0),
F = Gamma^2*P0*(d+1)/n0*(u0+v0)/(1+u0*v0)*(2*U1*Gamma^2*(d-1)*(u0+v0)*(1+u0*v0) +Fermi/d*C__1/C__0*(T0/mu0)^2*(v0^2*(d-u0^2)+2*u0*v0*(d-1)+d*u0^2-1)),
G = -d*Gamma*(1+u0*v0)/n0*(n0^2*AA^2/(1+u0*v0)*sigma_Q/ee^2+Gamma^2*(u0+v0)^2*(zeta+2*eta*(1-1/d)))
}:

v0 - eps*F/A:

eval(%, coefficients):
eval(%, v0 = u0*(d-1)/(u0^2-d)+sqrt(d)/Gamma^2/(u0^2-d)*sqrt(1+AA*Gamma^2*n0^2/P0/(d+1)*(d-u0^2))):
eval(%, Gamma = 1/sqrt(1-u0^2)):
eval(%, {u0 = U__B - eps*U1, P0 = P0 - eps*Fermi*P0*(C__1/C__0/d*(T0/mu0)^2)}):

v0__1 := convert(taylor(%, eps=0,2),polynom):
v0__0 := convert(taylor(%, eps=0,1),polynom):

# We only care that the order(epsilon) terms can be absored
v0__1 - v0__0:

expand(%):
simplify(%):

CodeTools:-Test(%,0):

### Verify that \mathcal{F} terms can be absorbed by redefinitions of u_0 and P_0 for isothermal

# Define a Kronecker delta function
# Source: https://stackoverflow.com/questions/15389034/is-there-a-kronecker-symbol-in-maple
delta := (m,n)-> `if`(evalb(m < n)::truefalse, # check if the two inputs can be compared
  `if`(m=n,1,0), # if they can be compared, check for equality
  'procname'(m,n)): # otherwise, return delta(m,n)

coefficients:=
{
A = 2*Gamma^2*(u0+v0)/(1+u0*v0)*P0*d/n0*(v0*(d+1-u0^2*K0)+u0*(d+1-K0)),
B = Gamma^2*P0/n0^2/d*(u0+v0)/(1+u0*v0)*(d^2*(u0+v0)^2*(K0*(d+3)-4*(d+1))+(1+u0*v0)^2*(K0*d^2+(d+1)*(-1+Heaviside(m)))), # Heaviside comes from P__2 = Heaviside*n1^2 term
C = -AA*n0*d*d1*d2/3*(u0+v0)/(1+u0*v0),
F = Gamma^2*d*P0/n0*(2*Gamma^2*(u0+v0)^2*(d+1-K0)*U1
    +(u0+v0)/(1+u0*v0)*C__1/C__0*(mu0/T0)^(2*m)*(   (d+1)*(u0+v0)^2*(1/d*delta(m,-1)+delta(m,1))
                                                 -(1+u0*v0)^2*((d-1)/d^2*delta(m,-1)+2*delta(m,1)))),
G = -Gamma^3*(1+u0*v0)/n0*(Gamma^2*(u0+v0)*(1+u0*v0)*(d+1)*sigma_Q_delta/ee^2*P0^2/n0^2*((v0*(d+1-K0*u0^2)+u0*(d+1-K0))*(d*(u0+v0)^2/(1+u0*v0)^2+Thermo_sigma_Q_delta-K0*d/(d+1)))
  +d*(u0+v0)^2*(zeta_delta+2*eta_delta*(1-1/d)))
}:

v0 - eps*F/A:

eval(%, coefficients):
eval(%, v0 = (u0*(K0-(d+1))+1/Gamma*sqrt(K0*(d+1)/Gamma^2+AA*n0^2/P0*(d+1-K0*u0^2)))/(d+1-u0^2*K0)):
eval(%, Gamma = 1/sqrt(1-u0^2)):

# Substitute new u0 and P0
eval(%, {
  u0 = U__B - eps*U1 + eps*2*C__1/C__0*(mu0/T0)^(2*m)*U__B/Gamma0^2/(d+1)*(-1/((d-1)*(d+U__B^2))*delta(m,-1) + delta(m,1)),
  P0 = P0 - eps*P0*C__1/C__0*(mu0/T0)^(2*m)/(d+1)*((d+1)*(U__B+v00)^2*(d^2*delta(m,-1)+delta(m,1))+(1+U__B*v00)^2*((U__B^2*(1-d)-2*d)*delta(m,-1)+2*delta(m,1))-2/Gamma0^2*(d*(d-1)*U__B*(U__B+v00)*delta(m,-1)+2*(1+U__B*v00)*delta(m,1))-d*(d-3)/Gamma0^4*delta(m,-1))/(d*(d+U__B^2)*(d*(U__B+v00)^2-(1+U__B*v00)^2)*delta(m,-1)+(U__B+v00)^2*delta(m,1))
}):
eval(%, v00= (U__B*(K0-(d+1))+1/Gamma0*sqrt(K0*(d+1)/Gamma0^2+AA*n0^2/P0*(d+1-K0*U__B^2)))/(d+1-U__B^2*K0)):
eval(%, Gamma0=1/sqrt(1-U__B^2)):
eval(%, K0=(d+1)/d*Heaviside(-m)):

temp := %:

# Check for Fermi case
eval(temp, m=1):

v0__1 := convert(taylor(%, eps=0,2),polynom):
v0__0 := convert(taylor(%, eps=0,1),polynom):

# We only care that the order(epsilon) terms can be absored
v0__1 - v0__0:

radnormal(%):
expand(%):

CodeTools:-Test(%,0):

# Check for Dirac case
eval(temp, m=-1):

v0__1 := convert(taylor(%, eps=0,2),polynom):
v0__0 := convert(taylor(%, eps=0,1),polynom):

# We only care that the order(epsilon) terms can be absored
v0__1 - v0__0:

radnormal(%):
expand(%):

CodeTools:-Test(%,0):

#############

#### Verify KdV coefficients are positive (for adiabatic or Fermi isothermal)

### Verify KdV coefficient $\mathcal{B}\mathcal{C}n_0$ is positive

## First, verify that the true velocities are equivalent to the cleaner ones
#lambda := AA*n0^2/P0/(d+1):

# Adiabatic velocities
v0s := [
v0p = u0*(d-1)/(u0^2-d)-sqrt(d)/Gamma^2/(u0^2-d)*sqrt(1+lambda*Gamma^2*(d-u0^2)),
v0m = u0*(d-1)/(u0^2-d)+sqrt(d)/Gamma^2/(u0^2-d)*sqrt(1+lambda*Gamma^2*(d-u0^2))
]:

# Isothermal Fermi velocities
v0s - [
v0p = (u0*(K0-(d+1))+1/Gamma*sqrt(K0*(d+1)/Gamma^2+AA*n0^2/P0*(d+1-K0*u0^2)))/(d+1-u0^2*K0),
v0m = (u0*(K0-(d+1))-1/Gamma*sqrt(K0*(d+1)/Gamma^2+AA*n0^2/P0*(d+1-K0*u0^2)))/(d+1-u0^2*K0)
]:

eval(%, {K0=(d+1)/d, lambda=AA*n0^2/P0/(d+1)}):
eval(%, Gamma=1/sqrt(1-u0^2)):
simplify(%) assuming d>0, u0^2<1:
CodeTools:-Test(%, [0=0,0=0]):

## Verify adiabatic BC is equivalent to isothermal Fermi BC
adi_BC := (3*d*(u0+v0p)^2-(1+u0*v0p)^2): # either works
adi_BC := (3*d*(u0+v0m)^2-(1+u0*v0m)^2):

Fermi_BC := (d^2*(u0+v0p)^2*(4*(d+1)-K0*(d+3))+(1+u0*v0p)^2*((d+1)*Heaviside(-m)-K0*d^2))/(d+1)/(d-1): # either works
Fermi_BC := (d^2*(u0+v0m)^2*(4*(d+1)-K0*(d+3))+(1+u0*v0m)^2*((d+1)*Heaviside(-m)-K0*d^2))/(d+1)/(d-1):

adi_BC - Fermi_BC:
eval(%, {K0=(d+1)/d,m=-1}):

simplify(%):
CodeTools:-Test(%, 0):

## Check that BC is positive at u0=0
eval(adi_BC, v0s):

expr := eval(%, Gamma = 1/sqrt(1-u0^2)) assuming lambda>0:

#plot(eval(expr,{d=2,lambda=1}),u0=-1..1);

eval(expr, u0=0):
signum(%) assuming d>0, lambda>0:
CodeTools:-Test(%,1):

## Check where it crosses zero
# Crosses at u0=\pm 1
CodeTools:-Test(limit(expr,u0=1),0):
CodeTools:-Test(limit(expr,u0=-1),0):

# Check other solutions
[solve(expr=0, u0)]:

% -
[sqrt(((sqrt(2*lambda*(3*d-1)+4)+lambda*sqrt(3*d))/(2-lambda))^2),
-sqrt(((sqrt(2*lambda*(3*d-1)+4)+lambda*sqrt(3*d))/(2-lambda))^2),
 sqrt(((sqrt(2*lambda*(3*d-1)+4)-lambda*sqrt(3*d))/(2-lambda))^2),
-sqrt(((sqrt(2*lambda*(3*d-1)+4)-lambda*sqrt(3*d))/(2-lambda))^2)
]:

expand(%):
simplify(%) assuming lambda>0,d>0:

CodeTools:-Test(%,[0,0,0,0]):

## Check that first solution is greater than unity
#sqrt(((sqrt(2*lambda*(3*d-1)+4)+lambda*sqrt(3*d))/(2-lambda))^2):
#plot(eval(%,d=2),lambda=0..5);
# Check that solution is unity for lambda=0
sqrt(((sqrt(2*lambda*(3*d-1)+4)+lambda*sqrt(3*d))/(2-lambda))^2):
eval(%,lambda=0):
CodeTools:-Test(%,1):

# Check that solution is increasing at lambda=0
sqrt(((sqrt(2*lambda*(3*d-1)+4)+lambda*sqrt(3*d))/(2-lambda))^2):
diff(%,lambda):
eval(%,lambda=0):
signum(%) assuming d>0:
CodeTools:-Test(%,1):

# Check that no choice of lambda causes the solution to cross unity except lambda=0 and lambda=2 (false solution: this is a non-removable singularity)
sqrt(((sqrt(2*lambda*(3*d-1)+4)+lambda*sqrt(3*d))/(2-lambda))^2)=1:
simplify({solve(%,lambda)}) assuming d>0:
CodeTools:-Test(%, {0,2}):

# Check that other side of lambda=2 singularity is also greater than unity
sqrt(((sqrt(2*lambda*(3*d-1)+4)+lambda*sqrt(3*d))/(2-lambda))^2)-1:
limit(%,lambda=infinity):
signum(%) assuming d>=1:
CodeTools:-Test(%,1):

## Check that second solution is greater than unity
#sqrt(((sqrt(2*lambda*(3*d-1)+4)-lambda*sqrt(3*d))/(2-lambda))^2):
#plot(eval(%,d=2),lambda=0..5);
# Check that solution is unity for lambda=0
sqrt(((sqrt(2*lambda*(3*d-1)+4)-lambda*sqrt(3*d))/(2-lambda))^2):
eval(%,lambda=0):
CodeTools:-Test(%,1):

# Check that solution is increasing at lambda=0
sqrt(((sqrt(2*lambda*(3*d-1)+4)-lambda*sqrt(3*d))/(2-lambda))^2):
diff(%,lambda):
eval(%,lambda=0):
signum(%) assuming d>0:
CodeTools:-Test(%,1):

# Check that no choice of lambda causes the solution to cross unity except lambda=0 and lambda=2 (false solution: this is a non-removable singularity)
sqrt(((sqrt(2*lambda*(3*d-1)+4)-lambda*sqrt(3*d))/(2-lambda))^2)=1:
simplify({solve(%,lambda)}) assuming d>0:
CodeTools:-Test(%, {0,2}):

# Check that other side of lambda=2 singularity is also greater than unity
sqrt(((sqrt(2*lambda*(3*d-1)+4)-lambda*sqrt(3*d))/(2-lambda))^2)-1:
limit(%,lambda=infinity):
signum(%) assuming d>=1:
CodeTools:-Test(%,1):

### Verify KdV coefficient $\mathcal{G}/\mathcal{A}$ is positive

## Verify adiabatic BC is equivalent to isothermal Fermi BC
adi_GA := (u0+v0p)*(v0p*(d-u0^2)+u0*(d-1)): # either works
adi_GA := (u0+v0m)*(v0m*(d-u0^2)+u0*(d-1)):

Fermi_GA := (u0+v0p)*(v0p*(d+1-u0^2*K0)+u0*(d+1-K0))/(d+1)*d: # either works
Fermi_GA := (u0+v0m)*(v0m*(d+1-u0^2*K0)+u0*(d+1-K0))/(d+1)*d:

adi_GA - Fermi_GA:
eval(%, {K0=(d+1)/d,m=-1}):

simplify(%):
CodeTools:-Test(%, 0):

## Check that this expression is positive
eval(adi_GA, v0s):

expr := eval(%, Gamma = 1/sqrt(1-u0^2)) assuming lambda>0:

#plot(eval(expr,{d=2,lambda=1}),u0=-1..1);

## Check that expr is positive for u0=0
eval(expr, u0=0):

signum(%) assuming d>0, lambda>0:
CodeTools:-Test(%, 1):

## Check zero-crossings are greater than unity
{solve(expr=0, u0)}:

map(abs,%) assuming d>0,lambda>0: # This way, we can combine the v0p and v0m case in a single check

convert(%,list):

crossings := [1,
sqrt(1+d*lambda),
sqrt((1+d*lambda)/(1+lambda))]:
# These are clearly >= 1 for lambda>0 and d>=1 (signum has trouble verifying the third crossing)

crossings - %%:

simplify(%) assuming d>0,lambda>0:

CodeTools:-Test(%, [0,0,0]):

## Investigate other term in $\mathcal{A}\mathcal{G}
1+u0*v0p: # either works
1+u0*v0m:

eval(%, v0s):

expr := eval(%, Gamma = 1/sqrt(1-u0^2)) assuming lambda>0:

#plot(eval(expr,{d=2,lambda=1}),u0=-1..1);

## Check that expr is positive for u0=0
eval(expr, u0=0):

signum(%) assuming d>0, lambda>0:
CodeTools:-Test(%, 1):

## Check where it crosses zero
# Crosses at u0=\pm 1
CodeTools:-Test(limit(expr,u0=1),0):
CodeTools:-Test(limit(expr,u0=-1),0):

## Check cleaner form of other zero-crossings
[solve(expr=0,u0)]:

% - [1/sqrt(1+lambda),-1/sqrt(1+lambda)]:

CodeTools:-Test(%, [0,0]):

#### Verify KdV coefficients are positive (for Dirac isothermal)

### KdV coefficient $\mathcal{B}\mathcal{C}n_0$ is manifestly positive (all squared quantities)

### Verify KdV coefficient $\mathcal{G}/\mathcal{A}$ is positive

# First, verify that the true velocities are equivalent to the cleaner ones
v0s := [
v0p = -u0+1/Gamma*sqrt(lambda),
v0m = -u0-1/Gamma*sqrt(lambda)
]:

v0s - [
v0p = (u0*(K0-(d+1))+1/Gamma*sqrt(K0*(d+1)/Gamma^2+AA*n0^2/P0*(d+1-K0*u0^2)))/(d+1-u0^2*K0),
v0m = (u0*(K0-(d+1))-1/Gamma*sqrt(K0*(d+1)/Gamma^2+AA*n0^2/P0*(d+1-K0*u0^2)))/(d+1-u0^2*K0)
]:

eval(%, {K0=0, lambda=AA*n0^2/P0/(d+1)}):
simplify(%) assuming d>0:
CodeTools:-Test(%, [0=0,0=0]):

## The only questionable term for the Dirac regime is 1+u0*v0
1+u0*v0p: # either works
1+u0*v0m:

eval(%, v0s):

expr := eval(%, Gamma = 1/sqrt(1-u0^2)) assuming lambda>0:

#plot(eval(expr,{d=2,lambda=1}),u0=-1..1);

## Check that expr is positive for u0=0
eval(expr, u0=0):

signum(%) assuming d>0, lambda>0:
CodeTools:-Test(%, 1):

## Check cleaner form of other zero-crossings
[solve(expr=0,u0)]:

% - [1,-1,1/sqrt(1+lambda),-1/sqrt(1+lambda)]:

CodeTools:-Test(%, [0,0,0,0]):

#############

### Check MMS simplifications of diff(c__1(t0,t1),t1)

## Verify diff(c__1)(t0,t1),t1) = diff(c__1(0,t1),t1)*(c__1(t0,t1)/c__1(t0,t1))^2

td := (t1 -> 45*A*C/4/G/B/c1(t1)):
c__1 := ((t0,t1) -> c1(t1)/(1+t0/td(t1))): # Note: c1(t1) is c__1(0,t1)

diff(c__1(t0,t1),t1) - diff(c1(t1),t1)*(c__1(t0,t1)/c1(t1))^2:

radnormal(%):
expand(%):
CodeTools:-Test(%, 0):

## Verify diff(c__1(0,t1),t1) = -c(0,t1)^2/(1+t1/t__d) (see writeup)

# Given this equation for c__1(t0,t1) (resulting from discussion of adjoints: see writeup)
diff(c__1(t0,t1),t1) = -c__1(t0,t1)^2*B*G/C/A*4/45:

# Show it is equivalent to the same equation with c__1(t0,t1) replaced by c__1(0,t1)
c1(t1)^2/c__1(t0,t1)^2*% - (diff(c1(t1),t1) = -c1(t1)^2*B*G/C/A*4/45):

radnormal(%):
expand(%):
CodeTools:-Test(%, 0=0):

#############

### Verify leading order charge and energy eqns are proportional for $T=0$ and $u0=0$ (aka, the first case Svintsov considers)
### However, they are inequivalent for $u0!=0$ or first-order corrections

# For the special case that $T=0$, we have $P = Pcoeff n^(2*Xi)$ with Svintsov's notation (see below)
# From the thermodnaymics alone, it can be shown (again, see Svintsov)
# that $Xi=3/4$ at $T=0$ (for d=2)
# Then, d(energy)/energy = 2*Xi*d(n)/n + (Xi-3/4)*d(T)/T becomes
# d(energy)/energy 2*Xi d(n)/n, so the energy no longer depends on
# temperature and energy can be solved as a function of solely density
# energy \propto n^(3/2) (or n^((d+1)/d) generally)
# Using this relation, we can show that the energy and charge eqns are
# proportional to each other (for $T=0$), so Svintsov is justified in
# ignoring the energy conservation equation
#
# Here, we will show that these two are proportional

## Show charge eqn and energy eqn are equivalent for leading order equations for u0=0
PDEs1 :=
[(-u0^2+1)^(1/2)*(n0/(-u0^2+1)^(1/2)*D[1](u__1)(x,t__0,t__1)+D[1](n__1)(x,t__0,t__1)/(-u0^2+1)^(1/2)*u0+n0/(-u0^2+1)^(3/2)*u0^2*D[1](u__1)(x,t__0,
t__1)+n0/(-u0^2+1)^(3/2)*u0*D[2](u__1)(x,t__0,t__1)+D[2](n__1)(x,t__0,t__1)/(-u0^2+1)^(1/2)) = 0, 2/(u0^2-1)^2*u0^2*D[1](u__1)(x,t__0,t__1)*P0+2/(u0^
2-1)^2*u0^2*D[1](u__1)(x,t__0,t__1)*P0*d+D[1](u__1)(x,t__0,t__1)*P0/(-u0^2+1)+2/(u0^2-1)^2*u0*D[2](u__1)(x,t__0,t__1)*P0+D[1](P__1)(x,t__0,t__1)*u0/(
-u0^2+1)+D[1](u__1)(x,t__0,t__1)*P0*d/(-u0^2+1)+D[1](P__1)(x,t__0,t__1)*d*u0/(-u0^2+1)+2/(u0^2-1)^2*u0*D[2](u__1)(x,t__0,t__1)*P0*d+D[2](P__1)(x,t__0
,t__1)*d/(-u0^2+1)+D[2](P__1)(x,t__0,t__1)/(-u0^2+1)-D[2](P__1)(x,t__0,t__1)+AA*(D[1](n__1)(x,t__0,t__1)/(-u0^2+1)^(1/2)+n0/(-u0^2+1)^(3/2)*u0*D[1](
u__1)(x,t__0,t__1))*n0/(-u0^2+1)^(1/2)*u0 = 0, 1/(-u0^2+1)^(1/2)*(1/(-u0^2+1)*D[2](u__1)(x,t__0,t__1)*P0+u0*D[2](P__1)(x,t__0,t__1)+1/(-u0^2+1)*D[2](
u__1)(x,t__0,t__1)*P0*d+1/(-u0^2+1)*u0*D[1](u__1)(x,t__0,t__1)*P0*d+1/(-u0^2+1)*u0*D[1](u__1)(x,t__0,t__1)*P0+D[1](P__1)(x,t__0,t__1))-1/(-u0^2+1)^(1
/2)*(-AA*(D[1](n__1)(x,t__0,t__1)/(-u0^2+1)^(1/2)+n0/(-u0^2+1)^(3/2)*u0*D[1](u__1)(x,t__0,t__1))*n0/(-u0^2+1)^(1/2)+AA*(D[1](n__1)(x,t__0,t__1)/(-u0^
2+1)^(1/2)+n0/(-u0^2+1)^(3/2)*u0*D[1](u__1)(x,t__0,t__1))*n0/(-u0^2+1)^(1/2)*u0^2) = 0]:

# Use T=0 thermo relation
eval(%, P__1 = ((x,t0,t1) -> P0*(d+1)/d/n0*n__1(x,t0,t1))):

PDEs1Simp := %:

GGamma0 := 1/sqrt(1-u0^2):

PDEs1Simp[1]*P0/n0*(d+1)/d*(d+u0^2)*GGamma0^2-PDEs1Simp[2]:
lhs(%)-rhs(%):

eval(%,u0=0):
expand(%):
radnormal(%):
simplify(%):

CodeTools:-Test(%, 0):

## Show charge eqn and energy eqn are *inequivalent* for leading order equations for u0!=0
PDEs1 :=
[(-u0^2+1)^(1/2)*(n0/(-u0^2+1)^(1/2)*D[1](u__1)(x,t__0,t__1)+D[1](n__1)(x,t__0,t__1)/(-u0^2+1)^(1/2)*u0+n0/(-u0^2+1)^(3/2)*u0^2*D[1](u__1)(x,t__0,
t__1)+n0/(-u0^2+1)^(3/2)*u0*D[2](u__1)(x,t__0,t__1)+D[2](n__1)(x,t__0,t__1)/(-u0^2+1)^(1/2)) = 0, 2/(u0^2-1)^2*u0^2*D[1](u__1)(x,t__0,t__1)*P0+2/(u0^
2-1)^2*u0^2*D[1](u__1)(x,t__0,t__1)*P0*d+D[1](u__1)(x,t__0,t__1)*P0/(-u0^2+1)+2/(u0^2-1)^2*u0*D[2](u__1)(x,t__0,t__1)*P0+D[1](P__1)(x,t__0,t__1)*u0/(
-u0^2+1)+D[1](u__1)(x,t__0,t__1)*P0*d/(-u0^2+1)+D[1](P__1)(x,t__0,t__1)*d*u0/(-u0^2+1)+2/(u0^2-1)^2*u0*D[2](u__1)(x,t__0,t__1)*P0*d+D[2](P__1)(x,t__0
,t__1)*d/(-u0^2+1)+D[2](P__1)(x,t__0,t__1)/(-u0^2+1)-D[2](P__1)(x,t__0,t__1)+AA*(D[1](n__1)(x,t__0,t__1)/(-u0^2+1)^(1/2)+n0/(-u0^2+1)^(3/2)*u0*D[1](
u__1)(x,t__0,t__1))*n0/(-u0^2+1)^(1/2)*u0 = 0, 1/(-u0^2+1)^(1/2)*(1/(-u0^2+1)*D[2](u__1)(x,t__0,t__1)*P0+u0*D[2](P__1)(x,t__0,t__1)+1/(-u0^2+1)*D[2](
u__1)(x,t__0,t__1)*P0*d+1/(-u0^2+1)*u0*D[1](u__1)(x,t__0,t__1)*P0*d+1/(-u0^2+1)*u0*D[1](u__1)(x,t__0,t__1)*P0+D[1](P__1)(x,t__0,t__1))-1/(-u0^2+1)^(1
/2)*(-AA*(D[1](n__1)(x,t__0,t__1)/(-u0^2+1)^(1/2)+n0/(-u0^2+1)^(3/2)*u0*D[1](u__1)(x,t__0,t__1))*n0/(-u0^2+1)^(1/2)+AA*(D[1](n__1)(x,t__0,t__1)/(-u0^
2+1)^(1/2)+n0/(-u0^2+1)^(3/2)*u0*D[1](u__1)(x,t__0,t__1))*n0/(-u0^2+1)^(1/2)*u0^2) = 0]:

# Use T=0 thermo relation
eval(%, P__1 = ((x,t0,t1) -> P0*(d+1)/d/n0*n__1(x,t0,t1))):

PDEs1Simp := %:

GGamma0 := 1/sqrt(1-u0^2):

PDEs1Simp[1]*P0/n0*(d+1)/d*(d+u0^2)*GGamma0^2-PDEs1Simp[2]:
lhs(%)-rhs(%):

expand(%):
radnormal(%):
simplify(%):

verify(%, 0):
CodeTools:-Test(%, false):

## Show charge eqn and energy eqn are *inequivalent* for first-order correction equations for u0=0
PDEs2 :=
[(-u0^2+1)^(1/2)*(-1/ee^2*u0/(-u0^2+1)^(1/2)*AA*(D[1,2](n__1)(x,t__0,t__1)/(-u0^2+1)^(1/2)+n0/(-u0^2+1)^(3/2)*u0*D[1,2](u__1)(x,t__0,t__1))*sigma_Q-2
/ee^2*T0*u0/(-u0^2+1)*(mu0*(D[1,2](n__1)(x,t__0,t__1)/n0-D[1,2](P__1)(x,t__0,t__1)/P0*(d-1)/(d+1))/T0-mu0/T0*(D[1,2](n__1)(x,t__0,t__1)/n0-D[1,2](
P__1)(x,t__0,t__1)/P0*(d-1)/(d+1)-3/Pi^2/(d+1)/d*mu0^2/T0^2*(D[1,2](n__2)(x,t__0,t__1)/n0*(d+1)-D[1,2](P__2)(x,t__0,t__1)/P0*d+(D[1](n__1)(x,t__0,
t__1)/n0-D[1](P__1)(x,t__0,t__1)/P0*(d-1)/(d+1))*d*(d+1)*(D[2](n__1)(x,t__0,t__1)/n0-D[2](P__1)(x,t__0,t__1)/P0*(d-1)/(d+1))+(n__1(x,t__0,t__1)/n0-
P__1(x,t__0,t__1)/P0*(d-1)/(d+1))*d*(d+1)*(D[1,2](n__1)(x,t__0,t__1)/n0-D[1,2](P__1)(x,t__0,t__1)/P0*(d-1)/(d+1))+1/3*Pi^2*(d+1)*d^2*T0^2/mu0^2*(D[1,
2](n__1)(x,t__0,t__1)/n0-D[1,2](P__1)(x,t__0,t__1)/P0*(d-1)/(d+1)))))*sigma_Q-1/ee^2*T0*u0^2/(-u0^2+1)*(mu0*(D[1,1](n__1)(x,t__0,t__1)/n0-D[1,1](P__1
)(x,t__0,t__1)/P0*(d-1)/(d+1))/T0-mu0/T0*(D[1,1](n__1)(x,t__0,t__1)/n0-D[1,1](P__1)(x,t__0,t__1)/P0*(d-1)/(d+1)-3/Pi^2/(d+1)/d*mu0^2/T0^2*(D[1,1](
n__2)(x,t__0,t__1)/n0*(d+1)-D[1,1](P__2)(x,t__0,t__1)/P0*d+(D[1](n__1)(x,t__0,t__1)/n0-D[1](P__1)(x,t__0,t__1)/P0*(d-1)/(d+1))^2*d*(d+1)+(n__1(x,t__0
,t__1)/n0-P__1(x,t__0,t__1)/P0*(d-1)/(d+1))*d*(d+1)*(D[1,1](n__1)(x,t__0,t__1)/n0-D[1,1](P__1)(x,t__0,t__1)/P0*(d-1)/(d+1))+1/3*Pi^2*(d+1)*d^2*T0^2/
mu0^2*(D[1,1](n__1)(x,t__0,t__1)/n0-D[1,1](P__1)(x,t__0,t__1)/P0*(d-1)/(d+1)))))*sigma_Q-1/ee^2*T0*(mu0*(D[1,1](n__1)(x,t__0,t__1)/n0-D[1,1](P__1)(x,
t__0,t__1)/P0*(d-1)/(d+1))/T0-mu0/T0*(D[1,1](n__1)(x,t__0,t__1)/n0-D[1,1](P__1)(x,t__0,t__1)/P0*(d-1)/(d+1)-3/Pi^2/(d+1)/d*mu0^2/T0^2*(D[1,1](n__2)(x
,t__0,t__1)/n0*(d+1)-D[1,1](P__2)(x,t__0,t__1)/P0*d+(D[1](n__1)(x,t__0,t__1)/n0-D[1](P__1)(x,t__0,t__1)/P0*(d-1)/(d+1))^2*d*(d+1)+(n__1(x,t__0,t__1)/
n0-P__1(x,t__0,t__1)/P0*(d-1)/(d+1))*d*(d+1)*(D[1,1](n__1)(x,t__0,t__1)/n0-D[1,1](P__1)(x,t__0,t__1)/P0*(d-1)/(d+1))+1/3*Pi^2*(d+1)*d^2*T0^2/mu0^2*(D
[1,1](n__1)(x,t__0,t__1)/n0-D[1,1](P__1)(x,t__0,t__1)/P0*(d-1)/(d+1)))))*sigma_Q+(2*n0/(-u0^2+1)^(3/2)*u0*u__1(x,t__0,t__1)+(3*n0/(-u0^2+1)^(5/2)*u0*
u__1(x,t__0,t__1)+n__1(x,t__0,t__1)/(-u0^2+1)^(3/2))*u0^2)*D[1](u__1)(x,t__0,t__1)+1/ee^2*T0*(mu0*(D[2,2](n__1)(x,t__0,t__1)/n0-D[2,2](P__1)(x,t__0,
t__1)/P0*(d-1)/(d+1))/T0-mu0/T0*(D[2,2](n__1)(x,t__0,t__1)/n0-D[2,2](P__1)(x,t__0,t__1)/P0*(d-1)/(d+1)-3/Pi^2/(d+1)/d*mu0^2/T0^2*(D[2,2](n__2)(x,t__0
,t__1)/n0*(d+1)-D[2,2](P__2)(x,t__0,t__1)/P0*d+(D[2](n__1)(x,t__0,t__1)/n0-D[2](P__1)(x,t__0,t__1)/P0*(d-1)/(d+1))^2*d*(d+1)+(n__1(x,t__0,t__1)/n0-
P__1(x,t__0,t__1)/P0*(d-1)/(d+1))*d*(d+1)*(D[2,2](n__1)(x,t__0,t__1)/n0-D[2,2](P__1)(x,t__0,t__1)/P0*(d-1)/(d+1))+1/3*Pi^2*(d+1)*d^2*T0^2/mu0^2*(D[2,
2](n__1)(x,t__0,t__1)/n0-D[2,2](P__1)(x,t__0,t__1)/P0*(d-1)/(d+1)))))*sigma_Q+(n0/(-u0^2+1)^(3/2)*u__1(x,t__0,t__1)+(3*n0/(-u0^2+1)^(5/2)*u0*u__1(x,
t__0,t__1)+n__1(x,t__0,t__1)/(-u0^2+1)^(3/2))*u0)*D[2](u__1)(x,t__0,t__1)+(D[3](n__1)(x,t__0,t__1)+D[2](n__2)(x,t__0,t__1))/(-u0^2+1)^(1/2)-1/ee^2*T0
/(-u0^2+1)*(mu0*(D[2,2](n__1)(x,t__0,t__1)/n0-D[2,2](P__1)(x,t__0,t__1)/P0*(d-1)/(d+1))/T0-mu0/T0*(D[2,2](n__1)(x,t__0,t__1)/n0-D[2,2](P__1)(x,t__0,
t__1)/P0*(d-1)/(d+1)-3/Pi^2/(d+1)/d*mu0^2/T0^2*(D[2,2](n__2)(x,t__0,t__1)/n0*(d+1)-D[2,2](P__2)(x,t__0,t__1)/P0*d+(D[2](n__1)(x,t__0,t__1)/n0-D[2](
P__1)(x,t__0,t__1)/P0*(d-1)/(d+1))^2*d*(d+1)+(n__1(x,t__0,t__1)/n0-P__1(x,t__0,t__1)/P0*(d-1)/(d+1))*d*(d+1)*(D[2,2](n__1)(x,t__0,t__1)/n0-D[2,2](
P__1)(x,t__0,t__1)/P0*(d-1)/(d+1))+1/3*Pi^2*(d+1)*d^2*T0^2/mu0^2*(D[2,2](n__1)(x,t__0,t__1)/n0-D[2,2](P__1)(x,t__0,t__1)/P0*(d-1)/(d+1)))))*sigma_Q-1
/ee^2/(-u0^2+1)^(1/2)*AA*(D[1,1](n__1)(x,t__0,t__1)/(-u0^2+1)^(1/2)+n0/(-u0^2+1)^(3/2)*u0*D[1,1](u__1)(x,t__0,t__1))*sigma_Q+D[1](n__1)(x,t__0,t__1)/
(-u0^2+1)^(1/2)*u__1(x,t__0,t__1)+(D[1](n__1)(x,t__0,t__1)/(-u0^2+1)^(3/2)*u0*u__1(x,t__0,t__1)+D[1](n__2)(x,t__0,t__1)/(-u0^2+1)^(1/2))*u0+D[2](n__1
)(x,t__0,t__1)/(-u0^2+1)^(3/2)*u0*u__1(x,t__0,t__1)+n0/(-u0^2+1)^(3/2)*u0*(D[3](u__1)(x,t__0,t__1)+D[2](u__2)(x,t__0,t__1))+n0/(-u0^2+1)^(3/2)*u0^2*D
[1](u__2)(x,t__0,t__1)+(n0/(-u0^2+1)^(3/2)*u0*u__1(x,t__0,t__1)+n__1(x,t__0,t__1)/(-u0^2+1)^(1/2))*D[1](u__1)(x,t__0,t__1)+n0/(-u0^2+1)^(1/2)*D[1](
u__2)(x,t__0,t__1)) = 0, (D[1](P__1)(x,t__0,t__1)*d*u__1(x,t__0,t__1)+D[1](P__2)(x,t__0,t__1)*d*u0+2*(-u0^3*D[1](P__1)(x,t__0,t__1)*d+D[1](P__1)(x,
t__0,t__1)*d*u0)/(u0^2-1)^2*u0*u__1(x,t__0,t__1))/(-u0^2+1)+(D[1](u__1)(x,t__0,t__1)*P__1(x,t__0,t__1)*d+D[1](u__2)(x,t__0,t__1)*P0*d-2*(D[1](u__1)(x
,t__0,t__1)*u0^2*P0*d-D[1](u__1)(x,t__0,t__1)*P0*d)/(u0^2-1)^2*u0*u__1(x,t__0,t__1))/(-u0^2+1)+2/d/(-u0^2+1)^(3/2)*u0^5*D[1,1](u__1)(x,t__0,t__1)/(u0
^2-1)^2*eta+4/d/(-u0^2+1)^(3/2)*u0^4*D[1,2](u__1)(x,t__0,t__1)/(u0^2-1)^2*eta-4/d/(-u0^2+1)^(3/2)*u0^2*D[1,2](u__1)(x,t__0,t__1)/(u0^2-1)^2*eta+2/d/(
-u0^2+1)^(3/2)*u0^3*D[2,2](u__1)(x,t__0,t__1)/(u0^2-1)^2*eta+6/d/(-u0^2+1)^(5/2)*u0^3*D[1,1](u__1)(x,t__0,t__1)*eta+10/d/(-u0^2+1)^(5/2)*u0^2*D[1,2](
u__1)(x,t__0,t__1)*eta+4/d/(-u0^2+1)^(5/2)*u0*D[2,2](u__1)(x,t__0,t__1)*eta-2/d/(-u0^2+1)^(3/2)*u0*D[2,2](u__1)(x,t__0,t__1)/(u0^2-1)^2*eta-2/d/(-u0^
2+1)^(3/2)*u0^3*D[1,1](u__1)(x,t__0,t__1)/(u0^2-1)^2*eta+2*(1/(u0^2-1)^2*u0*(D[3](u__1)(x,t__0,t__1)+D[2](u__2)(x,t__0,t__1))+(1/(u0^2-1)^2*u__1(x,
t__0,t__1)-4/(u0^2-1)^3*u0^2*u__1(x,t__0,t__1))*D[2](u__1)(x,t__0,t__1))*P0*d+2*(1/(u0^2-1)^2*u0^2*D[1](u__2)(x,t__0,t__1)+(2*u0*u__1(x,t__0,t__1)/(
u0^2-1)^2-4/(u0^2-1)^3*u0^3*u__1(x,t__0,t__1))*D[1](u__1)(x,t__0,t__1))*P0*d+(D[3](P__1)(x,t__0,t__1)*d+D[2](P__2)(x,t__0,t__1)*d+2*(-u0^2*D[2](P__1)
(x,t__0,t__1)*d+D[2](P__1)(x,t__0,t__1)*d)/(u0^2-1)^2*u0*u__1(x,t__0,t__1))/(-u0^2+1)-D[3](P__1)(x,t__0,t__1)-D[2](P__2)(x,t__0,t__1)+(AA*(D[1](n__1)
(x,t__0,t__1)/(-u0^2+1)^(1/2)+n0/(-u0^2+1)^(3/2)*u0*D[1](u__1)(x,t__0,t__1))*n0/(-u0^2+1)^(3/2)*u0*u__1(x,t__0,t__1)+(AA*(D[1](n__1)(x,t__0,t__1)/(-
u0^2+1)^(1/2)+n0/(-u0^2+1)^(3/2)*u0*D[1](u__1)(x,t__0,t__1))*n__1(x,t__0,t__1)+AA*(D[1](n__1)(x,t__0,t__1)/(-u0^2+1)^(3/2)*u0*u__1(x,t__0,t__1)+D[1](
n__2)(x,t__0,t__1)/(-u0^2+1)^(1/2)+n0/(-u0^2+1)^(3/2)*u0*D[1](u__2)(x,t__0,t__1)+(n0/(-u0^2+1)^(3/2)*u__1(x,t__0,t__1)+(3*n0/(-u0^2+1)^(5/2)*u0*u__1(
x,t__0,t__1)+n__1(x,t__0,t__1)/(-u0^2+1)^(3/2))*u0)*D[1](u__1)(x,t__0,t__1)+1/3*d1*d2*(D[1,1,1](n__1)(x,t__0,t__1)/(-u0^2+1)^(1/2)+n0/(-u0^2+1)^(3/2)
*u0*D[1,1,1](u__1)(x,t__0,t__1)))*n0)/(-u0^2+1)^(1/2))*u0+(D[1](u__1)(x,t__0,t__1)*P__1(x,t__0,t__1)+D[1](u__2)(x,t__0,t__1)*P0-2*(D[1](u__1)(x,t__0,
t__1)*u0^2*P0-D[1](u__1)(x,t__0,t__1)*P0)/(u0^2-1)^2*u0*u__1(x,t__0,t__1))/(-u0^2+1)+(D[1](P__1)(x,t__0,t__1)*u__1(x,t__0,t__1)+D[1](P__2)(x,t__0,
t__1)*u0+2*(-u0^3*D[1](P__1)(x,t__0,t__1)+D[1](P__1)(x,t__0,t__1)*u0)/(u0^2-1)^2*u0*u__1(x,t__0,t__1))/(-u0^2+1)+2*(1/(u0^2-1)^2*u0*(D[3](u__1)(x,
t__0,t__1)+D[2](u__2)(x,t__0,t__1))+(1/(u0^2-1)^2*u__1(x,t__0,t__1)-4/(u0^2-1)^3*u0^2*u__1(x,t__0,t__1))*D[2](u__1)(x,t__0,t__1))*P0+(D[3](P__1)(x,
t__0,t__1)+D[2](P__2)(x,t__0,t__1)+2*(-u0^2*D[2](P__1)(x,t__0,t__1)+D[2](P__1)(x,t__0,t__1))/(u0^2-1)^2*u0*u__1(x,t__0,t__1))/(-u0^2+1)+2*(1/(u0^2-1)
^2*u0^2*D[1](u__2)(x,t__0,t__1)+(2*u0*u__1(x,t__0,t__1)/(u0^2-1)^2-4/(u0^2-1)^3*u0^3*u__1(x,t__0,t__1))*D[1](u__1)(x,t__0,t__1))*P0+2/(u0^2-1)^2*u0^2
*D[1](u__1)(x,t__0,t__1)*P__1(x,t__0,t__1)*d+2/(u0^2-1)^2*u0*D[2](u__1)(x,t__0,t__1)*P__1(x,t__0,t__1)*d-D[1,2](u__1)(x,t__0,t__1)/(-u0^2+1)^(3/2)*
eta+D[1,2](u__1)(x,t__0,t__1)/(-u0^2+1)^(1/2)*zeta+2/(-u0^2+1)^(3/2)*u0*D[2,2](u__1)(x,t__0,t__1)/(u0^2-1)^2*eta-2/(-u0^2+1)^(5/2)*u0^2*D[1,2](u__1)(
x,t__0,t__1)*zeta+1/(-u0^2+1)^(5/2)*u0^4*D[1,2](u__1)(x,t__0,t__1)*eta-9/(-u0^2+1)^(5/2)*u0^2*D[1,2](u__1)(x,t__0,t__1)*eta-2/d/(-u0^2+1)^(3/2)*u0^2*
D[1,2](u__1)(x,t__0,t__1)*eta+4/(-u0^2+1)^(3/2)*u0^2*D[1,2](u__1)(x,t__0,t__1)/(u0^2-1)^2*eta+4/d*D[1,1](u__1)(x,t__0,t__1)*u0/(-u0^2+1)^(3/2)*eta+2/
(-u0^2+1)^(5/2)*u0^3*D[2,2](u__1)(x,t__0,t__1)*eta-1/(-u0^2+1)^(5/2)*u0^3*D[1,1](u__1)(x,t__0,t__1)*zeta-5/(-u0^2+1)^(5/2)*u0^3*D[1,1](u__1)(x,t__0,
t__1)*eta+2/(-u0^2+1)^(3/2)*u0^3*D[1,1](u__1)(x,t__0,t__1)/(u0^2-1)^2*eta-2/d*D[1,1](u__1)(x,t__0,t__1)*u0/(-u0^2+1)^(5/2)*eta-2/(-u0^2+1)^(3/2)*u0^3
*D[2,2](u__1)(x,t__0,t__1)/(u0^2-1)^2*eta-4/(-u0^2+1)^(3/2)*u0^4*D[1,2](u__1)(x,t__0,t__1)/(u0^2-1)^2*eta-2/(-u0^2+1)^(3/2)*u0^5*D[1,1](u__1)(x,t__0,
t__1)/(u0^2-1)^2*eta+1/(-u0^2+1)^(5/2)*u0*D[1,1](u__1)(x,t__0,t__1)*eta-2/d/(-u0^2+1)^(3/2)*u0*D[2,2](u__1)(x,t__0,t__1)*eta-1/(-u0^2+1)^(5/2)*u0*D[2
,2](u__1)(x,t__0,t__1)*zeta+AA*(D[1](n__1)(x,t__0,t__1)/(-u0^2+1)^(1/2)+n0/(-u0^2+1)^(3/2)*u0*D[1](u__1)(x,t__0,t__1))*n0/(-u0^2+1)^(1/2)*u__1(x,t__0
,t__1)+1/(-u0^2+1)^(3/2)*u0^2*D[1,2](u__1)(x,t__0,t__1)*zeta+2/(u0^2-1)^2*u0^2*D[1](u__1)(x,t__0,t__1)*P__1(x,t__0,t__1)+2/(-u0^2+1)^(3/2)*u0^2*D[1,2
](u__1)(x,t__0,t__1)*eta-2/d*D[1,2](u__1)(x,t__0,t__1)/(-u0^2+1)^(5/2)*eta+4/d*D[1,2](u__1)(x,t__0,t__1)/(-u0^2+1)^(3/2)*eta-3/(-u0^2+1)^(3/2)*u0*D[1
,1](u__1)(x,t__0,t__1)*eta-2/d*D[1,2](u__1)(x,t__0,t__1)/(-u0^2+1)^(1/2)*eta+4/(-u0^2+1)^(3/2)*u0*D[2,2](u__1)(x,t__0,t__1)*eta-6*D[2,2](u__1)(x,t__0
,t__1)*u0/(-u0^2+1)^(5/2)*eta-1/(-u0^2+1)^(3/2)*u0*D[1,1](u__1)(x,t__0,t__1)*zeta+2/(u0^2-1)^2*u0*D[2](u__1)(x,t__0,t__1)*P__1(x,t__0,t__1)+1/(-u0^2+
1)^(3/2)*u0*D[2,2](u__1)(x,t__0,t__1)*zeta+D[1,2](u__1)(x,t__0,t__1)/(-u0^2+1)^(1/2)*eta-D[1,2](u__1)(x,t__0,t__1)/(-u0^2+1)^(3/2)*zeta = 0, 1/(-u0^2
+1)^(1/2)*((1/(-u0^2+1)*u0*D[1](u__2)(x,t__0,t__1)+(1/(-u0^2+1)*u__1(x,t__0,t__1)-2/(u0^2-1)*u0^2*u__1(x,t__0,t__1)/(-u0^2+1))*D[1](u__1)(x,t__0,t__1
))*P0*d+(1/(-u0^2+1)*(D[3](u__1)(x,t__0,t__1)+D[2](u__2)(x,t__0,t__1))-2/(u0^2-1)*u0*u__1(x,t__0,t__1)/(-u0^2+1)*D[2](u__1)(x,t__0,t__1))*P0*d+D[1](
P__2)(x,t__0,t__1)+1/(-u0^2+1)*D[2](u__1)(x,t__0,t__1)*P__1(x,t__0,t__1)*d+(1/(-u0^2+1)*(D[3](u__1)(x,t__0,t__1)+D[2](u__2)(x,t__0,t__1))-2/(u0^2-1)*
u0*u__1(x,t__0,t__1)/(-u0^2+1)*D[2](u__1)(x,t__0,t__1))*P0+(1/(-u0^2+1)*u0*D[1](u__2)(x,t__0,t__1)+(1/(-u0^2+1)*u__1(x,t__0,t__1)-2/(u0^2-1)*u0^2*
u__1(x,t__0,t__1)/(-u0^2+1))*D[1](u__1)(x,t__0,t__1))*P0+u0*(D[3](P__1)(x,t__0,t__1)+D[2](P__2)(x,t__0,t__1))+u__1(x,t__0,t__1)*D[2](P__1)(x,t__0,
t__1)+1/(-u0^2+1)*u0*D[1](u__1)(x,t__0,t__1)*P__1(x,t__0,t__1)*d-D[2,2](u__1)(x,t__0,t__1)/(-u0^2+1)^(3/2)*eta+D[2,2](u__1)(x,t__0,t__1)/(-u0^2+1)^(1
/2)*eta-D[1,1](u__1)(x,t__0,t__1)/(-u0^2+1)^(1/2)*zeta-2*D[1,1](u__1)(x,t__0,t__1)/(-u0^2+1)^(1/2)*eta+1/(-u0^2+1)*D[2](u__1)(x,t__0,t__1)*P__1(x,
t__0,t__1)+2/d/(-u0^2+1)^(3/2)*u0^2*D[1,1](u__1)(x,t__0,t__1)*eta-1/(-u0^2+1)^(5/2)*u0^4*D[1,1](u__1)(x,t__0,t__1)*eta+1/(-u0^2+1)^(5/2)*u0^2*D[1,1](
u__1)(x,t__0,t__1)*eta+u0^2/(-u0^2+1)^(5/2)*D[2,2](u__1)(x,t__0,t__1)*eta+2/d*u0^2/(-u0^2+1)^(3/2)*D[2,2](u__1)(x,t__0,t__1)*eta-1/(-u0^2+1)^(5/2)*u0
^5*D[1,2](u__1)(x,t__0,t__1)*eta-1/(-u0^2+1)^(5/2)*u0^4*D[2,2](u__1)(x,t__0,t__1)*eta+1/(-u0^2+1)^(5/2)*u0*D[1,2](u__1)(x,t__0,t__1)*eta+2/d/(-u0^2+1
)^(3/2)*u0^3*D[1,2](u__1)(x,t__0,t__1)*eta+2/d/(-u0^2+1)^(3/2)*u0*D[1,2](u__1)(x,t__0,t__1)*eta+2/d*u0*D[1,2](u__1)(x,t__0,t__1)/(-u0^2+1)^(1/2)*eta-\
3/(-u0^2+1)^(3/2)*u0^2*D[1,1](u__1)(x,t__0,t__1)*eta+2/d*D[1,1](u__1)(x,t__0,t__1)/(-u0^2+1)^(1/2)*eta-4/(-u0^2+1)^(3/2)*u0*D[1,2](u__1)(x,t__0,t__1)
*eta-2*D[1,2](u__1)(x,t__0,t__1)*u0^3/(-u0^2+1)^(3/2)*eta-u0*D[1,2](u__1)(x,t__0,t__1)/(-u0^2+1)^(1/2)*eta-u0*D[1,2](u__1)(x,t__0,t__1)/(-u0^2+1)^(1/
2)*zeta-2*u0^2/(-u0^2+1)^(3/2)*D[2,2](u__1)(x,t__0,t__1)*eta-D[1,2](u__1)(x,t__0,t__1)*u0^3/(-u0^2+1)^(3/2)*zeta-u0^2/(-u0^2+1)^(3/2)*D[2,2](u__1)(x,
t__0,t__1)*zeta+1/(-u0^2+1)*u0*D[1](u__1)(x,t__0,t__1)*P__1(x,t__0,t__1)-1/(-u0^2+1)^(3/2)*u0^2*D[1,1](u__1)(x,t__0,t__1)*zeta-1/(-u0^2+1)^(3/2)*u0*D
[1,2](u__1)(x,t__0,t__1)*zeta)-1/(-u0^2+1)^(1/2)*(-AA*(D[1](n__1)(x,t__0,t__1)/(-u0^2+1)^(1/2)+n0/(-u0^2+1)^(3/2)*u0*D[1](u__1)(x,t__0,t__1))*n0/(-u0
^2+1)^(3/2)*u0*u__1(x,t__0,t__1)-(AA*(D[1](n__1)(x,t__0,t__1)/(-u0^2+1)^(1/2)+n0/(-u0^2+1)^(3/2)*u0*D[1](u__1)(x,t__0,t__1))*n__1(x,t__0,t__1)+AA*(D[
1](n__1)(x,t__0,t__1)/(-u0^2+1)^(3/2)*u0*u__1(x,t__0,t__1)+D[1](n__2)(x,t__0,t__1)/(-u0^2+1)^(1/2)+n0/(-u0^2+1)^(3/2)*u0*D[1](u__2)(x,t__0,t__1)+(n0/
(-u0^2+1)^(3/2)*u__1(x,t__0,t__1)+(3*n0/(-u0^2+1)^(5/2)*u0*u__1(x,t__0,t__1)+n__1(x,t__0,t__1)/(-u0^2+1)^(3/2))*u0)*D[1](u__1)(x,t__0,t__1)+1/3*d1*d2
*(D[1,1,1](n__1)(x,t__0,t__1)/(-u0^2+1)^(1/2)+n0/(-u0^2+1)^(3/2)*u0*D[1,1,1](u__1)(x,t__0,t__1)))*n0)/(-u0^2+1)^(1/2)+2*AA*(D[1](n__1)(x,t__0,t__1)/(
-u0^2+1)^(1/2)+n0/(-u0^2+1)^(3/2)*u0*D[1](u__1)(x,t__0,t__1))*n0/(-u0^2+1)^(1/2)*u0*u__1(x,t__0,t__1)+(AA*(D[1](n__1)(x,t__0,t__1)/(-u0^2+1)^(1/2)+n0
/(-u0^2+1)^(3/2)*u0*D[1](u__1)(x,t__0,t__1))*n0/(-u0^2+1)^(3/2)*u0*u__1(x,t__0,t__1)+(AA*(D[1](n__1)(x,t__0,t__1)/(-u0^2+1)^(1/2)+n0/(-u0^2+1)^(3/2)*
u0*D[1](u__1)(x,t__0,t__1))*n__1(x,t__0,t__1)+AA*(D[1](n__1)(x,t__0,t__1)/(-u0^2+1)^(3/2)*u0*u__1(x,t__0,t__1)+D[1](n__2)(x,t__0,t__1)/(-u0^2+1)^(1/2
)+n0/(-u0^2+1)^(3/2)*u0*D[1](u__2)(x,t__0,t__1)+(n0/(-u0^2+1)^(3/2)*u__1(x,t__0,t__1)+(3*n0/(-u0^2+1)^(5/2)*u0*u__1(x,t__0,t__1)+n__1(x,t__0,t__1)/(-
u0^2+1)^(3/2))*u0)*D[1](u__1)(x,t__0,t__1)+1/3*d1*d2*(D[1,1,1](n__1)(x,t__0,t__1)/(-u0^2+1)^(1/2)+n0/(-u0^2+1)^(3/2)*u0*D[1,1,1](u__1)(x,t__0,t__1)))
*n0)/(-u0^2+1)^(1/2))*u0^2) = 0]:

# Use T=0 thermo relation
eval(%, P__1 = ((x,t0,t1) -> P0*(d+1)/d/n0*n__1(x,t0,t1))):

# Remove higher-order terms
eval(%, P__2 = ((x,t0,t1) -> P0*(d+1)/d/n0*(n__2(x,t0,t1)+1/d/2*n__1(x,t0,t1)^2/n0))):
eval(%, n__2 = ((x,t0,t1) -> n__2Trav(x+v0*t0,t1))):

P0*(d+1)/n0*%[1]-%[2]:
lhs(%)-rhs(%):

eval(%,u0=0):
expand(%):
radnormal(%):
simplify(%):

verify(%, 0):
CodeTools:-Test(%,false):

#############

### Compare my results to Svintsovs's

## Check cleaner form of Svintsov's (linearized) solution to charge conservation eqn
SvintsovChargeDensity := n0*sqrt((1-uTrav(x+v0*t__0,t__1)^2)/(1-u0^2))^b*(u0+v)/(uTrav(x+v0*t__0,t__1)+v):

eval(SvintsovChargeDensity, {uTrav = ((x,t1) -> u0+eps*u1Trav(x,t1)),v=v0+eps*v1}):
SvintsovChargeDensityLin := convert(taylor(%,eps=0,2),polynom):

n0-eps*n0*u1Trav(x+v0*t__0,t__1)*(1/(v0+u0)+b*u0/(1-u0^2)):
%-SvintsovChargeDensityLin:

expand(%):
simplify(%):

CodeTools:-Test(%,0):

## Check Svintsov's charge cons solution satisfies my charge eqn
eval(PDEs1[1], n__1 = unapply((SvintsovChargeDensityLin-n0)/eps,x,t__0,t__1)):
eval(%, u__1 = ((x,t0,t1) -> u1Trav(x+v0*t0,t__1))):

eval(%, b=1): # My equations use b=1
expand(%):
simplify(%):

CodeTools:-Test(%,0=0):

## Check cleaner form of Svintsov's (linearized) thermo solution
SvintsovThermoP := P0/n0^(2*Xi)*abs(n(x,t__0,t__1))^(2*Xi): # $d=2$ thermo

eval(SvintsovThermoP, n = ((x,t0,t1) -> n0+eps*n__1(x,t0,t1))):
SvintsovThermoPLin := convert(taylor(%,eps=0,2),polynom) assuming n0+eps*n__1(x,t__0,t__1)>0:

P0+eps*P0*(2*Xi)*n__1(x,t__0,t__1)/n0:
%-SvintsovThermoPLin:

expand(%):
simplify(%):

CodeTools:-Test(%,0):

## Check Svintsov's solution, my dispersion, and Svintsov's thermo satisfy my mom eqn

# Apply Svintsov's thermo relation
eval(PDEs1[3], P__1 = unapply((SvintsovThermoPLin-P0)/eps,x,t__0,t__1)):

# Apply Svintsov's solution
eval(%, n__1 = unapply((SvintsovChargeDensityLin-n0)/eps,x,t__0,t__1)):
eval(%, u__1 = ((x,t0,t1) -> u1Trav(x+v0*t0,t__1))):

MomEqInU := %/D[1](u1Trav)(x+v0*t__0,t__1):

# Apply my dispersion relation
eval(%, v0 = (u0*(K0-(d+1))+1/GGamma0*sqrt(K0*(d+1)/GGamma0^2+AA*n0^2/P0*(d+1-K0*u0^2)))/(d+1-u0^2*K0)):

eval(%, b=1): # My equations use b=1
eval(%, K0=(d+1)/d): # Svintsov's solutions are valid in Fermi regime
eval(%, d=2): # Svintsov's thermo only valid for $d=2$
eval(%, Xi=3/4): # Our equations only overlap for $T=0$

expand(%):
radnormal(%):
simplify(%):

CodeTools:-Test(%,0=0):

## Check Svintsov's solution, Svintsov's dispersion, and Svintsov's thermo satisfy my mom eqn

# Apply Svintsov's thermo relation
eval(PDEs1[3], P__1 = unapply((SvintsovThermoPLin-P0)/eps,x,t__0,t__1)):

# Apply Svintsov's solution
eval(%, n__1 = unapply((SvintsovChargeDensityLin-n0)/eps,x,t__0,t__1)):
eval(%, u__1 = ((x,t0,t1) -> u1Trav(x+v0*t0,t__1))):

MomEqExpressedInU := %/D[1](u1Trav)(x+v0*t__0,t__1):

# Apply Svintsov's dispersion relation: change v0 -> -v0 to match my left-moving waves x+v0*t
eval(%, v0 = -(u0*((1+3*d+a)/2/(d+1)-Xi*(d+1+b)/(d+1)+GGammaSvin0)+sqrt(v0Lin^2*(1+GGammaSvin0)+u0^2*(((1+3*d+a)/2/(d+1)-Xi*(d+1+b)/(d+1)+GGammaSvin0)^2-(1+GGammaSvin0)*((2*d+a)/(d+1)-2*Xi*(d+b)/(d+1)+GGammaSvin0))))/(1+GGammaSvin0)):

eval(%, GGammaSvin0 = u0^2/(1-u0^2)*(a-2*b*Xi)):
eval(%, v0Lin = 1/sqrt(d)*sqrt(1+AA*d*n0^2/P0/(d+1))):
eval(%, {a=2,b=1}): # My equations use a=2, b=1
eval(%, Xi=3/4): # Our equations only overlap for $T=0$
eval(%, d=2): # Svintsov's thermo only valid for $d=2$

expand(%):
simplify(%):

verify(%, 0=0):
CodeTools:-Test(%,true):

## Equivalently, check Svintsov's solution, Svintsov's dispersion, and my thermo satisfy my energy eqn

# Apply my thermo relation
eval(PDEs1[2], P__1 = ((x,t0,t1) -> P0*(d+1)/d*n__1(x,t0,t1)/n0)):

# Apply Svintsov's solution
eval(%, n__1 = unapply((SvintsovChargeDensityLin-n0)/eps,x,t__0,t__1)):
eval(%, u__1 = ((x,t0,t1) -> u1Trav(x+v0*t0,t__1))):

MomEqExpressedInU := %/D[1](u1Trav)(x+v0*t__0,t__1):

# Apply Svintsov's dispersion relation: change v0 -> -v0 to match my left-moving waves x+v0*t
eval(%, v0 = -(u0*((1+3*d+a)/2/(d+1)-Xi*(d+1+b)/(d+1)+GGammaSvin0)+sqrt(v0Lin^2*(1+GGammaSvin0)+u0^2*(((1+3*d+a)/2/(d+1)-Xi*(d+1+b)/(d+1)+GGammaSvin0)^2-(1+GGammaSvin0)*((2*d+a)/(d+1)-2*Xi*(d+b)/(d+1)+GGammaSvin0))))/(1+GGammaSvin0)):

eval(%, GGammaSvin0 = u0^2/(1-u0^2)*(a-2*b*Xi)):
eval(%, v0Lin = 1/sqrt(d)*sqrt(1+AA*d*n0^2/P0/(d+1))):
eval(%, {a=2,b=1}): # My equations use a=2, b=1
eval(%, Xi=3/4): # Our equations only overlap for $T=0$
eval(%, d=2): # Svintsov's thermo only valid for $d=2$

expand(%):
simplify(%):

verify(%, 0=0):
CodeTools:-Test(%,true):

## Check Svintsov's solution and Svintsov's dispersion satisfy Svintsov's mom eqn
linUNot0 :=
D(DeltaNTrav)(-t*v+x)*((((-2*b+2)*Xi+a-2)*d*U0^4-2*v*(((-2*b+1)*d-b+1)*Xi+(a-3/2)*d+1/2*a-1/2)*U0^3+((d+1)*(-2*Xi*b+a-1)*v^2+(-2*b-2*d+2)*Xi+a+2*d)*
U0^2-v*((-2*b-2*d-2)*Xi+a+3*d+1)*U0+(d+1)*v^2-2*Xi)*P0+AA*N0^2*(U0-1)*(U0+1)*(-U0^2+1)^(-Xi*b+1/2*a))/P0/(d+1)/N0/(U0^2-1):

v0LinCurrent :=
(U0*((1+3*d+a)/2/(d+1)-Xi*(d+1+b)/(d+1)+Gamma0)+sqrt(v0Lin^2*(1+Gamma0)+U0^2*(((1+3*d+a)/2/(d+1)-Xi*(d+1+b)/(d+1)+Gamma0)^2-(1+Gamma0)*((2*d+a)/(d+1)-2*Xi*(d+b)/(d+1)+Gamma0))))/(1+Gamma0):

eval(linUNot0, v=v0LinCurrent):

eval(%, v0Lin = sqrt(2/3*Xi)*sqrt(1+1/GGamma0^(a-2*b*Xi)*AA*N0^2/2/Xi/P0)):
eval(%, u0=U0): # To account for GGamma0=1/sqrt(1-u0^2) rather than GGamma0=1/sqrt(1-U0^2)
eval(%, Gamma0 = U0^2/(1-U0^2)*(a-2*b*Xi)):
eval(%, d=2): # Svintsov's thermo only valid for $d=2$

expand(%):
radnormal(%):
simplify(%):

CodeTools:-Test(%,0):

## Check Svintsov's solution, my dispersion, and Svintsov's thermo satisfy Svintsov's mom eqn

# My dispersion relation: change v0 -> -v0 to match right-moving waves x-v0*t
v0LinCurrentMe := -(U0*(K0-(d+1))+1/GGamma0*sqrt(K0*(d+1)/GGamma0^2+AA*(N0*GGamma0^(-b))^2/(P0*GGamma0^(-2*b*Xi))*(d+1-K0*U0^2)))/(d+1-U0^2*K0):

# Apply to Svintsov' solution with Svintsov's thermo in Svintsov's mom eqn
eval(linUNot0,v=v0LinCurrentMe):

eval(%, v0Lin = sqrt(2/3*Xi)*sqrt(1+1/GGamma0^(a-2*b*Xi)*AA*N0^2/2/Xi/P0)):
eval(%, u0=U0): # To account for GGamma0=1/sqrt(1-u0^2) rather than GGamma0=1/sqrt(1-U0^2)
eval(%, Gamma0 = U0^2/(1-U0^2)*(a-2*b*Xi)):
eval(%, {a=2,b=1}): # My equations use a=2, b=1
eval(%, Xi=3/4): # Our equations only overlap for $T=0$
eval(%, K0=(d+1)/d): # Svintsov's solutions are valid in Fermi regime
eval(%, d=2): # Svintsov's thermo only valid for $d=2$

expand(%):
simplify(%):

verify(%, 0):
CodeTools:-Test(%,true):

## Re-derive Svintsov equation in his terms (upper case letters) and check Svintsov dispersion
Gamma := 1/sqrt(1-U(x,t)^2):
assume(d::integer,d>0,U(x,t)<1,U(x,t)>-1,N(x,t)>0):

(diff(Rho(x,t)*U(x,t),t) + diff(P(x,t)*(1+d*U(x,t)^2),x) - ee*N(x,t)*diff(Phi(x,t),x))/Rho(x,t):
eval(%,Rho = ((x,t) -> (d+1)*P(x,t))):
eval(%, Phi = ((x,t) -> AA/(-ee)*(N(x,t) + eps*d1*d2/3*diff(N(x,t),x$2)))):
eval(%, P = ((x,t) -> Gamma^(a-2*b*Xi)*P0/N0^(2*Xi)*abs(N(x,t))^(2*Xi))):
eval(%, U = ((x,t) -> v*(N(x,t) - N0)/N(x,t) + U0*N0/N(x,t))):

eval(%, N = ((x,t) -> N0+eps*DeltaNTrav(x-v*t))):
linUNot0 := convert(taylor(%,eps=0,2),polynom)/eps:

v0LinCurrent :=
(U0*((1+3*d+a)/2/(d+1)-Xi*(d+1+b)/(d+1)+Gamma0)+sqrt(v0Lin^2*(1+Gamma0)+U0^2*(((1+3*d+a)/2/(d+1)-Xi*(d+1+b)/(d+1)+Gamma0)^2-(1+Gamma0)*((2*d+a)/(d+1)-2*Xi*(d+b)/(d+1)+Gamma0))))/(1+Gamma0):

eval(linUNot0, v=v0LinCurrent):

eval(%, v0Lin = sqrt(2/3*Xi)*sqrt(1+1/GGamma0^(a-2*b*Xi)*AA*N0^2/2/Xi/P0)):
eval(%, GGamma0 = 1/sqrt(1-U0^2)):
eval(%, Gamma0 = U0^2/(1-U0^2)*(a-2*b*Xi)):

eval(%, Xi=3/4): # Our equations only overlap for $T=0$
eval(%, d=2): # Svintsov's thermo only valid for $d=2$

expand(%):
radnormal(%):

# assuming U(x,t)>-1 puts assumptions on x and t which affects later calculations; clear them
unassign('x','t'):

CodeTools:-Test(%,0):

## Re-derive Svintsov equation in my terms (lower case letters) and check Svintsov dispersion
Gamma := 1/sqrt(1-u(x,t)^2):
assume(d::integer,d>0,u(x,t)<1,u(x,t)>-1,n(x,t)>0):

(diff(Gamma^a*(p(x,t)+e(x,t))*u(x,t),t) + diff(Gamma^a*((p(x,t)+e(x,t))*u(x,t)^2+p(x,t)/Gamma^2),x) - Gamma^b*ee*n(x,t)*diff(phi(x,t),x))/Rho(x,t):

eval(%,Rho = ((x,t) -> Gamma^a*(p(x,t)+e(x,t)))):
eval(%, phi = ((x,t) -> AA/(-ee)*(Gamma^b*n(x,t) + eps*d1*d2/3*diff(Gamma^b*n(x,t),x$2)))):
eval(%, e = ((x,t) -> d*p(x,t))):
eval(%, p = ((x,t) -> p0/n0^(2*Xi)*abs(n(x,t))^(2*Xi))):
# replace n instead of u since factors of Gamma make solving for u tricky
eval(%, n = ((x,t) -> n0*sqrt((1-uTrav(x-v*t)^2)/(1-u0^2))^b*(u0-v)/(uTrav(x-v*t)-v))):

eval(%, u = ((x,t) -> uTrav(x-v*t))):
eval(%, uTrav = ((x) -> u0+eps*deltaUTrav(x))):
linUNot0 := convert(taylor(%,eps=0,2),polynom)/eps:

# Svintsov's dispersion relation
v0LinCurrent :=
(u0*((1+3*d+a)/2/(d+1)-Xi*(d+1+b)/(d+1)+Gamma0)+sqrt(v0Lin^2*(1+Gamma0)+u0^2*(((1+3*d+a)/2/(d+1)-Xi*(d+1+b)/(d+1)+Gamma0)^2-(1+Gamma0)*((2*d+a)/(d+1)-2*Xi*(d+b)/(d+1)+Gamma0))))/(1+Gamma0):

eval(linUNot0, v=v0LinCurrent):

eval(%, v0Lin = sqrt(2/3*Xi)*sqrt(1+1/GGamma0^(a-2*b)*AA*n0^2/2/Xi/p0)):
eval(%, GGamma0 = 1/sqrt(1-u0^2)):
eval(%, Gamma0 = u0^2/(1-u0^2)*(a-2*b*Xi)):

eval(%, Xi=3/4): # Our equations only overlap for $T=0$
eval(%, {a=2,b=1}):
eval(%, d=2): # Svintsov's thermo only valid for $d=2$

expand(%):
radnormal(%):

# assuming U(x,t)>-1 puts assumptions on x and t which affects later calculations; clear them
unassign('x','t'):

CodeTools:-Test(%,0):

#############

### Re-do Svintsov's analysis
assume(d::integer,d>0):
Gamma := 1/sqrt(1-u(x,t)^2):

## Dictionary
# lowercase is mine, uppercase is Svintsovs
a := 5: # Because of different choices of Fermi-Dirac distribution, our definitions differ: Svintsov=5, We=2
b := 3: # Because of different choices of Fermi-Dirac distribution, our definitions differ: Svintsov=3, We=1
e := (x,t) -> d*p(x,t):
p := (x,t) -> Gamma^(-a)*P(x,t):
E := (x,t) -> d*P(x,t):
Rho := (x,t) -> P(x,t)+E(x,t):
n := (x,t) -> Gamma^(-b)*N(x,t):
u := (x,t) -> U(x,t):
phi := (x,t) -> Phi(x,t):
S0 := v0:
S0Lin := v0Lin:
BBeta := U:
BBeta0 := v:

# Divide out a factor of Rho to match Svintsov
momEq := (diff(Gamma^a*(p(x,t)+e(x,t))*u(x,t),t) +
  diff(Gamma^a*((p(x,t)+e(x,t))*u(x,t)^2+p(x,t)/Gamma^2),x) - Gamma^b*ee*n(x,t)*diff(phi(x,t),x))/Rho(x,t):

MomEq := (diff(Rho(x,t)*U(x,t),t) + diff(P(x,t)*(1+d*U(x,t)^2),x) - ee*N(x,t)*diff(Phi(x,t),x))/Rho(x,t):

# Verify our equations are the same under suitable transformation of variables
momEq - MomEq:
simplify(%):
CodeTools:-Test(%,0):

# Gating
Phi := (x,t) -> AA/(-ee)*(N(x,t) + eps*d1*d2/3*diff(N(x,t),x$2)): # Gating

# Thermo
# d(E(x,t)) = Gamma^2*a*E(x,t)*U(x,t)*d(U(x,t)) + 2*Gamma^(a-b)*N(x,t)*d(Mu(x,t))
# d(N(x,t)) = Gamma^2*b*N(x,t)*U(x,t)*d(U(x,t)) + Gamma^(b-c)*<E^{-1}(x,t)>*d(Mu(x,t))
#   with <E^{-1}(x,t)> =/= E^{-1}(x,t) the average inverse energy
# These imply:
# d(E(x,t))/E(x,t) = U(x,t)*Gamma^2*(a-2*b*Xi)*d(U(x,t)) + 2*Xi*d(N(x,t))/N(x,t)
#   with Xi = N(x,t)^2/E(x,t)/<E^{-1}(x,t)>
# Or equivalently
# d(e(x,t))/e(x,t) = 2*xi*d(n(x,t))/n(x,t)
#   with xi = n(x,t)^2/e(x,t)/<e^{-1}(x,t)>, where we made use of the fact that
#   <E^{-1}(x,t)> = Gamma^c <e^{-1}(x,t)> and a-2*b+c=0, which will hold for any
#   distribution function f(\vec{p}) = 1/(1+exp((Gamma^m*p*(1-u*cos(theta))-mu)/T) for any m::integer
#   since a = 5-3*m, b = 3-2*m, c = 1-m, (Svintsov has m=0, we have m=1)
#
# d(e(x,t))/e(x,t) = 2*xi*d(n(x,t))/n(x,t) can be solved to give e(x,t) \propto n(x,t)^(2*xi), or
P := (x,t) -> Gamma^(a-2*b*Xi)*P0/N0^(2*Xi)*abs(N(x,t))^(2*Xi): # $d=2$ thermo

# Special case $T=0$
#Xi := 3/4: # Fermi liquid regime

# Ensure Gamma real and n(x,t) is either positive or negative
assume(U(x,t)<1,U(x,t)>-1,N(x,t)>0):

## Check form of full, nonlinear equation
GGamma := U(x,t)^2*Gamma^2*(a-2*b*Xi):
ReducedMomEq :=
diff(U(x,t),t)*(1+GGamma)+U(x,t)*diff(U(x,t),x)*((a+4)/3-2*(b+3)/3*Xi+GGamma)
  +2/3*Xi/N(x,t)*(1-U(x,t)^2)*diff(N(x,t),x)-N(x,t)/Rho(x,t)*diff(ee*Phi(x,t),x):

ReducedMomEq := diff(U(x,t),t)*(1+GGamma) +
  ((2*d+a)/(d+1)-2*Xi*(d+1+b)/(d+1)+GGamma)*diff(U(x,t),x)*U(x,t)
  +2/(d+1)*Xi/N(x,t)*diff(N(x,t),x)*(1-U(x,t)^2)
  - ee*N(x,t)/Rho(x,t)*diff(Phi(x,t),x):

ReducedMomEq-momEq:
# Use charge conservation equation to replace diff(N(x,t),t) = -
# diff(N(x,t)*U(x,t)) (but write it in terms of n(x,t) and u(x,t))
#PDEtools:-dsubs(diff(n(x,t),t) = -Gamma^(-b)*(diff(N(x,t)*U(x,t),x)+b*Gamma^2*U(x,t)*N(x,t)*diff(U(x,t),t)),%):
PDEtools:-dsubs(diff(N(x,t),t) = -diff(N(x,t)*U(x,t),x),%):
eval(%,d=2): # Thermo relation only valid for $d=2$
expand(%):
simplify(%):

CodeTools:-Test(%,0):

## Check $u_0 \neq 0$ linearized equations
# Assume wave-like solution
DeltaN := (x,t) -> DeltaNTrav(x-v*t):

# Solution to charge conservation equation
U := unapply(expand(v*(N(x,t) - N0)/N(x,t) + U0*N0/N(x,t)),x,t):
eval(U(x,t)-U0, N = ((x,t) -> N0+eps*DeltaN(x,t))):
DeltaU := unapply(convert(taylor(%,eps=0,2),polynom)/eps,x,t):

## Compare to ours
eval(momEq, N = ((x,t) -> N0+eps*DeltaN(x,t))):
linUNot0 := convert(taylor(%,eps=0,2),polynom)/eps:

eval(ReducedMomEq, N = ((x,t) -> N0+eps*DeltaN(x,t))):
LinUNot0 := convert(taylor(%,eps=0,2),polynom)/eps:

# Check that they're equal
LinUNot0-linUNot0:

eval(%,d=2): # Thermo relation only valid for $d=2$
expand(%):
radnormal(%):
simplify(%):

CodeTools:-Test(%,0):

## Check $u_0 = 0$ dispersion relation
Gamma0 := 1/sqrt(1-U0^2):
v0 := sqrt(2/3*Xi*(1+AA*N(x,t)^2/2/Xi/P(x,t))):
eval(%, N = ((x,t) -> N0+eps*DeltaN(x,t))):
v0Lin := convert(taylor(%,eps=0,1),polynom):

eval(LinUNot0,v=%):
eval(%,U0=0):
eval(%,d=2): # Thermo relation only valid for $d=2$
expand(%):

CodeTools:-Test(%,0):

## Check Svintsov linearized equation
GGamma0 := U0^2/(1-U0^2)*(a-2*b*Xi):
(-v*(1+GGamma0)+U0*((2*d+a)/(d+1)-2*Xi*(d+1+b)/(d+1)+GGamma0))*diff(DeltaU(x,t),x) + v0Lin^2/N0*diff(DeltaN(x,t),x)
  -2/(d+1)*Xi/N0*diff(DeltaN(x,t),x)*U0^2:

LinUNot0-%:
eval(%,d=2): # Thermo relation only valid for $d=2$
expand(%):
radnormal(%):
simplify(%):

CodeTools:-Test(%,0):

## Check $u_0 \neq 0$ dispersion relation
v0LinCurrent := (U0*((1+3*d+a)/2/(d+1)-Xi*(d+1+b)/(d+1)+GGamma0)+sqrt(v0Lin^2*(1+GGamma0)+U0^2*(((1+3*d+a)/2/(d+1)-Xi*(d+1+b)/(d+1)+GGamma0)^2-(1+GGamma0)*((2*d+a)/(d+1)-2*Xi*(d+b)/(d+1)+GGamma0))))/(1+GGamma0):

eval(linUNot0, v=v0LinCurrent):
eval(%,d=2): # Thermo relation only valid for $d=2$
expand(%):
radnormal(%):

CodeTools:-Test(%,0):

# Check U0=0 nonlinear equation
N := unapply(NTrav(x-v*t),x,t):
Nu := (x,t) -> (N(x,t)-N0)/N0:

# Svintsov's equation
#F := S0^2-1/2-BBeta0*BBeta(x,t)^2*(BBeta(x,t)+BBeta0)/2/(Nu(x,t)+1)^(3/2)/(1-BBeta(x,t)^2)+(1-BBeta(x,t)^2)/2/sqrt(Nu(x,t)+1)-BBeta0^2/sqrt(Nu(x,t)+1)^3:

# Corrected equation
F := S0^2-1/2*BBeta(x,t)^2-BBeta0^2*1/(1+Nu(x,t))-BBeta0^2*BBeta(x,t)^2*1/(1+Nu(x,t))^2/(1-BBeta(x,t)^2)*(a-2*Xi*b)
+((2*d+a)/(d+1)-2*Xi*(d+1+b)/(d+1))*BBeta0^2*1/(1+Nu(x,t))^2*Nu(x,t):

NonLinEq := F*diff(Nu(x,t),x)*sqrt(d1*d2/3) + eps*(S0^2-1/2)*diff(Nu(x,t),x$3)*sqrt(d1*d2/3)^3:

# Assume d1, d2 positive
assume(d1>0,d2>0):

# Check that nonlinear equation is valid
(1+Nu(x,t))*ReducedMomEq-NonLinEq*sqrt(3/d1/d2):
eval(%,d=2): # Thermo relation only valid for $d=2$
eval(%,U0=0):
eval(%,Xi=3/4): # Svintsov only gives NonLinKdV for mu/T>>1 implies Xi=3/4
expand(%):
simplify(%):

CodeTools:-Test(%,0):

# Expand S0^2
eval(S0^2, NTrav = ((x) -> N0*(1+eps*NuTrav(x)))):
S0squareCorrection := convert(taylor(%,eps=0,2),polynom):
% - (S0Lin^2+eps*N0^2*NuTrav(x-v*t)*2*(1-Xi)*AA/3/P0):
eval(%,U0=0):
expand(%):

CodeTools:-Test(%,0):


## Check U0=0 KdV equation
NTrav := (x) -> N0*(1+eps*NuTrav(x)):

eval(NonLinEq, U0=0):
KdV := convert(taylor(%,eps=0,3),polynom):

FLin := S0Lin^2-BBeta0^2+eps*NuTrav(x-v*t)*(N0^2*2*(1-Xi)*AA/3/P0
  +BBeta0^2*(1+(2*d+a)/(d+1)-2*Xi*(d+1+b)/(d+1))):
FLin*diff(Nu(x,t),x)*sqrt(d1*d2/3) + eps*(S0Lin^2-1/2)*diff(Nu(x,t),x$3)*sqrt(d1*d2/3)^3:
eval(%, U0=0):

KdV-%:
expand(%):

CodeTools:-Test(%,0):

# Double check cleaner form of U0=0 KdV equation
S0Lin^2-BBeta0^2+eps*NuTrav(x-v*t)*(1-Xi)*(2*S0Lin^2-4/3*Xi+4*BBeta0^2):
% - FLin:

eval(%, {d=2,a=5,b=3}):
eval(%, U0=0):

expand(%):

CodeTools:-Test(%,0):

# Simplify form of KdV
A := (S0Lin^2-BBeta0^2)/eps:
B := N0^2*2*(1-Xi)*AA/3/P0 +BBeta0^2*(1+(2*d+a)/(d+1)-2*Xi*(d+1+b)/(d+1)):
C := (S0Lin^2-1/2)*d1*d2/3:

A*D(NuTrav)(x-v*t) +B*NuTrav(x-v*t)*D(NuTrav)(x-v*t) +C*D[1,1,1](NuTrav)(x-v*t):
KdVClean := eval(%,U0=0):

%-KdV/sqrt(d1*d2/3)/eps^2:
expand(%):

CodeTools:-Test(%,0):

# Check solution to KdV

#KdV := 0 = a*D(f)(x) + b*f(x)*D(f)(x) + c*D[1,1,1](f)(x):
#f(x) = -3*a/b*sech(x/2*sqrt(-a/c))^2:
#verify(pdetest(%, KdV),0);

NMax := -3*A/B:
NMax*sech(x/2*sqrt(B/3/C*NMax))^2:
KdVSol := unapply(eval(%,U0=0),x):

eval(KdVClean, NuTrav = KdVSol):
expand(%):
simplify(%):

CodeTools:-Test(%,0):

# Check explicit solution to KdV for Fermi Regime
NMax := 3*(BBeta0^2-S0Lin^2)/(eps*(N0^2*AA/6/P0 +BBeta0^2*(1+(2*d+a)/(d+1)-3/2*(d+1+b)/(d+1)))):
NMax*sech(x/2*sqrt(2*(N0^2/2*AA/3/P0 +BBeta0^2*(1+(2*d+a)/(d+1)-3/2*(d+1+b)/(d+1)))/(2*S0Lin^2-1)/d1/d2*NMax))^2:
KdVSol := unapply(eval(%,U0=0),x):

eval(KdVClean, NuTrav = KdVSol):
eval(%,Xi=3/4): # Fermi regime
expand(%):
simplify(%):

CodeTools:-Test(%,0):

# Check that Svintsov's solution *doesn't* work
NMax := (BBeta0^2-S0Lin^2)/(eps*(S0Lin^2*(1+(2*d+a)/(d+1)-3/2*(d+1+b)/(d+1)))):
NMax*sech(x/2*sqrt(3*(S0Lin^2*(1+(2*d+a)/(d+1)-3/2*(d+1+b)/(d+1)))/(2*S0Lin^2-1)/d1/d2*NMax))^2:
KdVSol := unapply(eval(%,U0=0),x):

eval(KdVClean, NuTrav = KdVSol):
eval(%,Xi=3/4): # Fermi regime
expand(%):
simplify(%):

verify(%,0):
CodeTools:-Test(%,false):

# Simplify form of KdV, expanding v = v0+epsv1
v := v0Lin + eps*v1:

subs(x-v*t=Z,KdV):
eval(%, v=v0Lin+eps*v1):
eval(%,U0=0):
expand(%/eps^2):
convert(taylor(%,eps=0,1),polynom):
KdVTrue := subs(Z=x-eval(v,U0=0)*t,%):

# Check expanded coefficients
A := convert(taylor(expand((S0Lin^2-BBeta0^2)/eps),eps=0,1),polynom):
B := convert(taylor(N0^2*2*(1-Xi)*AA/3/P0 +BBeta0^2*(1+(2*d+a)/(d+1)-2*Xi*(d+1+b)/(d+1)),eps=0,1),polynom):
C := (S0Lin^2-1/2)*d1*d2/3:

Asimp := -2*S0Lin*v1:
Bsimp := N0^2*2*(1-Xi)*AA/3/P0 +S0Lin^2*(1+(2*d+a)/(d+1)-2*Xi*(d+1+b)/(d+1)):
Csimp := (S0Lin^2-1/2)*d1*d2/3:

[A,B,C]-[Asimp,Bsimp,Csimp]:
expand(%):

CodeTools:-Test(%,[0,0,0]):

# Check expanded KdV equation
A*D(NuTrav)(x-v*t) +B*NuTrav(x-v*t)*D(NuTrav)(x-v*t) +C*D[1,1,1](NuTrav)(x-v*t):
KdVClean := eval(%,U0=0):

%-KdVTrue/sqrt(d1*d2/3):
expand(%):
radnormal(%):

CodeTools:-Test(%,0):

# Check solution to expanded KdV

#KdV := 0 = a*D(f)(x) + b*f(x)*D(f)(x) + c*D[1,1,1](f)(x):
#f(x) = -3*a/b*sech(x/2*sqrt(-a/c))^2:
#verify(pdetest(%, KdV),0);

NMax := -3*A/B:
NMax*sech(x/2*sqrt(B/3/C*NMax))^2:
KdVSol := unapply(eval(%,U0=0),x):

eval(KdVClean, NuTrav = KdVSol):
expand(%):
simplify(%):

CodeTools:-Test(%,0):

# Check explicit solution to expanded KdV for Fermi Regime
NMax := 3*(2*S0Lin*v1)/(N0^2*AA/6/P0 +S0Lin^2*(1+(2*d+a)/(d+1)-3/2*(d+1+b)/(d+1))):
NMax*sech(x/2*sqrt(2*(N0^2/2*AA/3/P0 +S0Lin^2*(1+(2*d+a)/(d+1)-3/2*(d+1+b)/(d+1)))/(2*S0Lin^2-1)/d1/d2*NMax))^2:
KdVSol := unapply(eval(%,U0=0),x):

eval(KdVClean, NuTrav = KdVSol):
eval(%,Xi=3/4): # Fermi regime
expand(%):
simplify(%):

CodeTools:-Test(%,0):

# Check that Svintsov's expanded solution *doesn't* work
(BBeta0^2-S0Lin^2)/(eps*(S0Lin^2*(1+(2*d+a)/(d+1)-3/2*(d+1+b)/(d+1)))):
NMax := convert(taylor(expand(%),eps=0,1),polynom):
NMax*sech(x/2*sqrt(3*(S0Lin^2*(1+(2*d+a)/(d+1)-3/2*(d+1+b)/(d+1)))/(2*S0Lin^2-1)/d1/d2*NMax))^2:
KdVSol := unapply(eval(%,U0=0),x):

eval(KdVClean, NuTrav = KdVSol):
eval(%,Xi=3/4): # Fermi regime
expand(%):
simplify(%):

verify(%,0):
CodeTools:-Test(%,false):

# Check correction to Svintsov's expanded solution
correction1 := 3:
correction2 := 2:

(BBeta0^2-S0Lin^2)/(eps*(S0Lin^2*(1+(2*d+a)/(d+1)-3/2*(d+1+b)/(d+1)))):
NMax := correction1*convert(taylor(%,eps=0,1),polynom):
NMax*sech(x/2*sqrt(3*(S0Lin^2*(1+(2*d+a)/(d+1)-3/2*(d+1+b)/(d+1)))/(2*S0Lin^2-1)/d1/d2*NMax/correction1*correction2))^2:
KdVSol := unapply(eval(%,U0=0),x):

eval(KdVClean, NuTrav = KdVSol):
eval(%,Xi=3/4): # Fermi regime
expand(%):

CodeTools:-Test(%,0):

#############

restart:
### Re-do Akbari's Bernoulli Pseudo-potential method
# u(x,t) = u(x+vt)
u := (x) -> -v*(1-1/n(x)):
P := (x) -> Pcoeff*n(x)^((d+1)/d):

# D[1,1](phi)(x) = rho(x)
rho := (x) -> 4*Pi*e*n0*(n(x)-1):

((d+1)*P(x)*(v*D(u)(x)+u(x)*D(u)(x))+D(P)(x)+0*u(x)*v*D(P)(x))/(e*n0*n(x))-D(phi)(x):

expand(%):
simplify(%):

int(%, x):

phi := unapply(solve(%, phi(x)),x):

phi(x):

print(%):
quit:

eval(phi(x), n = (x -> N)):
diff(%, N):
eval(%, N = n(x)):

F := unapply(%,x):

eval(-F(x)*rho(x), n = (x -> N)):
int(%,N=1..NN) assuming NN>0:
eval(%, NN = n(x)):

U := unapply(%,x):

# Actual constants
spheredMinus1 := 2*Pi^(d/2)/GAMMA(d/2):
Pcoeff := 2*Pi*hbar*v_F/(d+1)*(d/4/spheredMinus1)^(1/d):
hbar := 1:
v_F := 1:
n0 := 1:

# Evaluate pseudopotential
U(x):

# Choose arbitrary constants
eval(%,d=2):
eval(%,v=0.8):

eval(%, n = (x -> N)):

plot(%, N=0.9..1.2):

print(%):

# Evaluate second derivative
eval(U(x), n = (x -> N)):
diff(%,N,N):
eval(%,N=1):

solve(%=0,v):

print(%):
