#!/home/tzdyrski/bin/maple -q
#
# Solves the Van der Pol oscillator using the method of multiple scales.
#
# Written for Maple 2018
# Thomas Zdyrski (tzdyrski@ucsd.edu)
# 14 April 2018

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
CodeTools:-Test(Graphene(1),
[[u__0(t__0,x)*D[1](u__0)(t__0,x)*n__1(t__0,x)+(u__0(t__0,x)*D[1](u__1)(t__0,x)+u__1(t__0,x)*D[1](u__0)(t__0,x))*n__0(t__0,x)+(1+1/2*u__0(t__0,x)^2)*D[1](n__1)(t__0,x)+u__0(t__0,x)*u__1(t__0,x)*D[1](n__0)(t__0,x)+u__0(t__0,x)^2*D[2](u__0)(t__0,x)*n__1(t__0,x)+(u__0(t__0,x)^2*D[2](u__1)(t__0,x)+2*u__0(t__0,x)*u__1(t__0,x)*D[2](u__0)(t__0,x))*n__0(t__0,x)+(1+1/2*u__0(t__0,x)^2)*D[2](n__0)(t__0,x)*u__1(t__0,x)+((1+1/2*u__0(t__0,x)^2)*D[2](n__1)(t__0,x)+u__0(t__0,x)*u__1(t__0,x)*D[2](n__0)(t__0,x))*u__0(t__0,x)+(1+1/2*u__0(t__0,x)^2)*n__0(t__0,x)*D[2](u__1)(t__0,x)+((1+1/2*u__0(t__0,x)^2)*n__1(t__0,x)+u__0(t__0,x)*u__1(t__0,x)*n__0(t__0,x))*D[2](u__0)(t__0,x) = 0, 2*(1+1/2*u__0(t__0,x)^2)*(e__0(t__0,x)+P__0(t__0,x))*u__0(t__0,x)*D[1](u__1)(t__0,x)+2*((1+1/2*u__0(t__0,x)^2)*(e__0(t__0,x)+P__0(t__0,x))*u__1(t__0,x)+((1+1/2*u__0(t__0,x)^2)*(e__1(t__0,x)+P__1(t__0,x))+u__0(t__0,x)*u__1(t__0,x)*(e__0(t__0,x)+P__0(t__0,x)))*u__0(t__0,x))*D[1](u__0)(t__0,x)+(1+1/2*u__0(t__0,x)^2)^2*(D[1](e__1)(t__0,x)+D[1](P__1)(t__0,x))+2*(1+1/2*u__0(t__0,x)^2)*u__0(t__0,x)*u__1(t__0,x)*(D[1](e__0)(t__0,x)+D[1](P__0)(t__0,x))+2*(1+1/2*u__0(t__0,x)^2)*(e__0(t__0,x)+P__0(t__0,x))*u__0(t__0,x)^2*D[2](u__1)(t__0,x)+2*(2*(1+1/2*u__0(t__0,x)^2)*u__0(t__0,x)*u__1(t__0,x)*(e__0(t__0,x)+P__0(t__0,x))+((1+1/2*u__0(t__0,x)^2)*(e__1(t__0,x)+P__1(t__0,x))+u__0(t__0,x)*u__1(t__0,x)*(e__0(t__0,x)+P__0(t__0,x)))*u__0(t__0,x)^2)*D[2](u__0)(t__0,x)+(1+1/2*u__0(t__0,x)^2)^2*(D[2](e__0)(t__0,x)+D[2](P__0)(t__0,x))*u__1(t__0,x)+((1+1/2*u__0(t__0,x)^2)^2*(D[2](e__1)(t__0,x)+D[2](P__1)(t__0,x))+2*(1+1/2*u__0(t__0,x)^2)*u__0(t__0,x)*u__1(t__0,x)*(D[2](e__0)(t__0,x)+D[2](P__0)(t__0,x)))*u__0(t__0,x)+(1+1/2*u__0(t__0,x)^2)^2*(e__0(t__0,x)+P__0(t__0,x))*D[2](u__1)(t__0,x)+((1+1/2*u__0(t__0,x)^2)^2*(e__1(t__0,x)+P__1(t__0,x))+2*(1+1/2*u__0(t__0,x)^2)*u__0(t__0,x)*u__1(t__0,x)*(e__0(t__0,x)+P__0(t__0,x)))*D[2](u__0)(t__0,x)-D[1](P__1)(t__0,x) = (1+1/2*u__0(t__0,x)^2)*n__0(t__0,x)*AA*D[2](n__0)(t__0,x)*u__1(t__0,x)+((1+1/2*u__0(t__0,x)^2)*n__0(t__0,x)*AA*(D[2](n__1)(t__0,x)+d1*d2*D[2,2,2](n__0)(t__0,x))+((1+1/2*u__0(t__0,x)^2)*n__1(t__0,x)+u__0(t__0,x)*u__1(t__0,x)*n__0(t__0,x))*AA*D[2](n__0)(t__0,x))*u__0(t__0,x), (1+1/2*u__0(t__0,x)^2)^2*(e__0(t__0,x)+P__0(t__0,x))*(D[1](u__1)(t__0,x)+u__0(t__0,x)*D[2](u__1)(t__0,x)+u__1(t__0,x)*D[2](u__0)(t__0,x))+((1+1/2*u__0(t__0,x)^2)^2*(e__1(t__0,x)+P__1(t__0,x))+2*(1+1/2*u__0(t__0,x)^2)*u__0(t__0,x)*u__1(t__0,x)*(e__0(t__0,x)+P__0(t__0,x)))*(D[1](u__0)(t__0,x)+u__0(t__0,x)*D[2](u__0)(t__0,x)) = -u__0(t__0,x)*D[1](P__1)(t__0,x)-u__1(t__0,x)*D[1](P__0)(t__0,x)-D[2](P__1)(t__0,x)+n__0(t__0,x)*ee*(1+1/2*u__0(t__0,x)^2)*(AA/ee*(D[2](n__1)(t__0,x)+d1*d2*D[2,2,2](n__0)(t__0,x))-u__0(t__0,x)^2*AA/ee*(D[2](n__1)(t__0,x)+d1*d2*D[2,2,2](n__0)(t__0,x))-2*u__0(t__0,x)*u__1(t__0,x)*AA/ee*D[2](n__0)(t__0,x))+(n__0(t__0,x)*ee*u__0(t__0,x)*u__1(t__0,x)+n__1(t__0,x)*ee*(1+1/2*u__0(t__0,x)^2))*(AA/ee*D[2](n__0)(t__0,x)-u__0(t__0,x)^2*AA/ee*D[2](n__0)(t__0,x))]],
label="1st-Order Dissipationless Code Generation"):

CodeTools:-Test(Graphene(2),
[[u__0(t__0,t__1,x)*D[1](u__0)(t__0,t__1,x)*n__1(t__0,t__1,x)+(u__0(t__0,t__1,x)*(D[2](u__0)(t__0,t__1,x)+D[1](u__1)(t__0,t__1,x))+u__1(t__0,t__1,x)*D[1](u__0)(t__0,t__1,x))*n__0(t__0,t__1,x)+(1+1/2*u__0(t__0,t__1,x)^2)*(D[2](n__0)(t__0,t__1,x)+D[1](n__1)(t__0,t__1,x))+u__0(t__0,t__1,x)*u__1(t__0,t__1,x)*D[1](n__0)(t__0,t__1,x)+u__0(t__0,t__1,x)^2*D[3](u__0)(t__0,t__1,x)*n__1(t__0,t__1,x)+(u__0(t__0,t__1,x)^2*D[3](u__1)(t__0,t__1,x)+2*u__0(t__0,t__1,x)*u__1(t__0,t__1,x)*D[3](u__0)(t__0,t__1,x))*n__0(t__0,t__1,x)+(1+1/2*u__0(t__0,t__1,x)^2)*D[3](n__0)(t__0,t__1,x)*u__1(t__0,t__1,x)+((1+1/2*u__0(t__0,t__1,x)^2)*D[3](n__1)(t__0,t__1,x)+u__0(t__0,t__1,x)*u__1(t__0,t__1,x)*D[3](n__0)(t__0,t__1,x))*u__0(t__0,t__1,x)+(1+1/2*u__0(t__0,t__1,x)^2)*n__0(t__0,t__1,x)*D[3](u__1)(t__0,t__1,x)+((1+1/2*u__0(t__0,t__1,x)^2)*n__1(t__0,t__1,x)+u__0(t__0,t__1,x)*u__1(t__0,t__1,x)*n__0(t__0,t__1,x))*D[3](u__0)(t__0,t__1,x) = 0, 2*(1+1/2*u__0(t__0,t__1,x)^2)*(e__0(t__0,t__1,x)+P__0(t__0,t__1,x))*u__0(t__0,t__1,x)*(D[2](u__0)(t__0,t__1,x)+D[1](u__1)(t__0,t__1,x))+2*((1+1/2*u__0(t__0,t__1,x)^2)*(e__0(t__0,t__1,x)+P__0(t__0,t__1,x))*u__1(t__0,t__1,x)+((1+1/2*u__0(t__0,t__1,x)^2)*(e__1(t__0,t__1,x)+P__1(t__0,t__1,x))+u__0(t__0,t__1,x)*u__1(t__0,t__1,x)*(e__0(t__0,t__1,x)+P__0(t__0,t__1,x)))*u__0(t__0,t__1,x))*D[1](u__0)(t__0,t__1,x)+(1+1/2*u__0(t__0,t__1,x)^2)^2*(D[2](e__0)(t__0,t__1,x)+D[1](e__1)(t__0,t__1,x)+D[2](P__0)(t__0,t__1,x)+D[1](P__1)(t__0,t__1,x))+2*(1+1/2*u__0(t__0,t__1,x)^2)*u__0(t__0,t__1,x)*u__1(t__0,t__1,x)*(D[1](e__0)(t__0,t__1,x)+D[1](P__0)(t__0,t__1,x))+2*(1+1/2*u__0(t__0,t__1,x)^2)*(e__0(t__0,t__1,x)+P__0(t__0,t__1,x))*u__0(t__0,t__1,x)^2*D[3](u__1)(t__0,t__1,x)+2*(2*(1+1/2*u__0(t__0,t__1,x)^2)*(e__0(t__0,t__1,x)+P__0(t__0,t__1,x))*u__0(t__0,t__1,x)*u__1(t__0,t__1,x)+((1+1/2*u__0(t__0,t__1,x)^2)*(e__1(t__0,t__1,x)+P__1(t__0,t__1,x))+u__0(t__0,t__1,x)*u__1(t__0,t__1,x)*(e__0(t__0,t__1,x)+P__0(t__0,t__1,x)))*u__0(t__0,t__1,x)^2)*D[3](u__0)(t__0,t__1,x)+(1+1/2*u__0(t__0,t__1,x)^2)^2*(D[3](e__0)(t__0,t__1,x)+D[3](P__0)(t__0,t__1,x))*u__1(t__0,t__1,x)+((1+1/2*u__0(t__0,t__1,x)^2)^2*(D[3](e__1)(t__0,t__1,x)+D[3](P__1)(t__0,t__1,x))+2*(1+1/2*u__0(t__0,t__1,x)^2)*u__0(t__0,t__1,x)*u__1(t__0,t__1,x)*(D[3](e__0)(t__0,t__1,x)+D[3](P__0)(t__0,t__1,x)))*u__0(t__0,t__1,x)+(1+1/2*u__0(t__0,t__1,x)^2)^2*(e__0(t__0,t__1,x)+P__0(t__0,t__1,x))*D[3](u__1)(t__0,t__1,x)+((1+1/2*u__0(t__0,t__1,x)^2)^2*(e__1(t__0,t__1,x)+P__1(t__0,t__1,x))+2*(1+1/2*u__0(t__0,t__1,x)^2)*(e__0(t__0,t__1,x)+P__0(t__0,t__1,x))*u__0(t__0,t__1,x)*u__1(t__0,t__1,x))*D[3](u__0)(t__0,t__1,x)-D[2](P__0)(t__0,t__1,x)-D[1](P__1)(t__0,t__1,x) = (1+1/2*u__0(t__0,t__1,x)^2)*n__0(t__0,t__1,x)*AA*D[3](n__0)(t__0,t__1,x)*u__1(t__0,t__1,x)+((1+1/2*u__0(t__0,t__1,x)^2)*n__0(t__0,t__1,x)*AA*(D[3](n__1)(t__0,t__1,x)+d1*d2*D[3,3,3](n__0)(t__0,t__1,x))+((1+1/2*u__0(t__0,t__1,x)^2)*n__1(t__0,t__1,x)+u__0(t__0,t__1,x)*u__1(t__0,t__1,x)*n__0(t__0,t__1,x))*AA*D[3](n__0)(t__0,t__1,x))*u__0(t__0,t__1,x), (1+1/2*u__0(t__0,t__1,x)^2)^2*(e__0(t__0,t__1,x)+P__0(t__0,t__1,x))*(D[2](u__0)(t__0,t__1,x)+D[1](u__1)(t__0,t__1,x)+u__0(t__0,t__1,x)*D[3](u__1)(t__0,t__1,x)+u__1(t__0,t__1,x)*D[3](u__0)(t__0,t__1,x))+((1+1/2*u__0(t__0,t__1,x)^2)^2*(e__1(t__0,t__1,x)+P__1(t__0,t__1,x))+2*(1+1/2*u__0(t__0,t__1,x)^2)*(e__0(t__0,t__1,x)+P__0(t__0,t__1,x))*u__0(t__0,t__1,x)*u__1(t__0,t__1,x))*(D[1](u__0)(t__0,t__1,x)+u__0(t__0,t__1,x)*D[3](u__0)(t__0,t__1,x)) = -u__0(t__0,t__1,x)*(D[2](P__0)(t__0,t__1,x)+D[1](P__1)(t__0,t__1,x))-u__1(t__0,t__1,x)*D[1](P__0)(t__0,t__1,x)-D[3](P__1)(t__0,t__1,x)+n__0(t__0,t__1,x)*ee*(1+1/2*u__0(t__0,t__1,x)^2)*(AA/ee*(D[3](n__1)(t__0,t__1,x)+d1*d2*D[3,3,3](n__0)(t__0,t__1,x))-u__0(t__0,t__1,x)^2*AA/ee*(D[3](n__1)(t__0,t__1,x)+d1*d2*D[3,3,3](n__0)(t__0,t__1,x))-2*u__0(t__0,t__1,x)*u__1(t__0,t__1,x)*AA/ee*D[3](n__0)(t__0,t__1,x))+(n__0(t__0,t__1,x)*ee*u__0(t__0,t__1,x)*u__1(t__0,t__1,x)+n__1(t__0,t__1,x)*ee*(1+1/2*u__0(t__0,t__1,x)^2))*(AA/ee*D[3](n__0)(t__0,t__1,x)-u__0(t__0,t__1,x)^2*AA/ee*D[3](n__0)(t__0,t__1,x))], [u__0(t__0,t__1,x)*D[1](u__0)(t__0,t__1,x)*n__2(t__0,t__1,x)+(u__0(t__0,t__1,x)*(D[2](u__0)(t__0,t__1,x)+D[1](u__1)(t__0,t__1,x))+u__1(t__0,t__1,x)*D[1](u__0)(t__0,t__1,x))*n__1(t__0,t__1,x)+(u__0(t__0,t__1,x)*(D[2](u__1)(t__0,t__1,x)+D[1](u__2)(t__0,t__1,x))+u__1(t__0,t__1,x)*(D[2](u__0)(t__0,t__1,x)+D[1](u__1)(t__0,t__1,x))+u__2(t__0,t__1,x)*D[1](u__0)(t__0,t__1,x))*n__0(t__0,t__1,x)+(1+1/2*u__0(t__0,t__1,x)^2)*(D[2](n__1)(t__0,t__1,x)+D[1](n__2)(t__0,t__1,x))+u__0(t__0,t__1,x)*u__1(t__0,t__1,x)*(D[2](n__0)(t__0,t__1,x)+D[1](n__1)(t__0,t__1,x))+(u__0(t__0,t__1,x)*u__2(t__0,t__1,x)+1/2*u__1(t__0,t__1,x)^2)*D[1](n__0)(t__0,t__1,x)+u__0(t__0,t__1,x)^2*D[3](u__0)(t__0,t__1,x)*n__2(t__0,t__1,x)+(u__0(t__0,t__1,x)^2*D[3](u__1)(t__0,t__1,x)+2*u__0(t__0,t__1,x)*u__1(t__0,t__1,x)*D[3](u__0)(t__0,t__1,x))*n__1(t__0,t__1,x)+(u__0(t__0,t__1,x)^2*D[3](u__2)(t__0,t__1,x)+2*u__0(t__0,t__1,x)*u__1(t__0,t__1,x)*D[3](u__1)(t__0,t__1,x)+(2*u__0(t__0,t__1,x)*u__2(t__0,t__1,x)+u__1(t__0,t__1,x)^2)*D[3](u__0)(t__0,t__1,x))*n__0(t__0,t__1,x)+(1+1/2*u__0(t__0,t__1,x)^2)*D[3](n__0)(t__0,t__1,x)*u__2(t__0,t__1,x)+((1+1/2*u__0(t__0,t__1,x)^2)*D[3](n__1)(t__0,t__1,x)+u__0(t__0,t__1,x)*u__1(t__0,t__1,x)*D[3](n__0)(t__0,t__1,x))*u__1(t__0,t__1,x)+((1+1/2*u__0(t__0,t__1,x)^2)*D[3](n__2)(t__0,t__1,x)+u__0(t__0,t__1,x)*u__1(t__0,t__1,x)*D[3](n__1)(t__0,t__1,x)+(u__0(t__0,t__1,x)*u__2(t__0,t__1,x)+1/2*u__1(t__0,t__1,x)^2)*D[3](n__0)(t__0,t__1,x))*u__0(t__0,t__1,x)+(1+1/2*u__0(t__0,t__1,x)^2)*n__0(t__0,t__1,x)*D[3](u__2)(t__0,t__1,x)+((1+1/2*u__0(t__0,t__1,x)^2)*n__1(t__0,t__1,x)+u__0(t__0,t__1,x)*u__1(t__0,t__1,x)*n__0(t__0,t__1,x))*D[3](u__1)(t__0,t__1,x)+((1+1/2*u__0(t__0,t__1,x)^2)*n__2(t__0,t__1,x)+u__0(t__0,t__1,x)*u__1(t__0,t__1,x)*n__1(t__0,t__1,x)+(u__0(t__0,t__1,x)*u__2(t__0,t__1,x)+1/2*u__1(t__0,t__1,x)^2)*n__0(t__0,t__1,x))*D[3](u__0)(t__0,t__1,x) = 0, 2*(1+1/2*u__0(t__0,t__1,x)^2)*(e__0(t__0,t__1,x)+P__0(t__0,t__1,x))*u__0(t__0,t__1,x)*(D[2](u__1)(t__0,t__1,x)+D[1](u__2)(t__0,t__1,x))+2*((1+1/2*u__0(t__0,t__1,x)^2)*(e__0(t__0,t__1,x)+P__0(t__0,t__1,x))*u__1(t__0,t__1,x)+((1+1/2*u__0(t__0,t__1,x)^2)*(e__1(t__0,t__1,x)+P__1(t__0,t__1,x))+u__0(t__0,t__1,x)*u__1(t__0,t__1,x)*(e__0(t__0,t__1,x)+P__0(t__0,t__1,x)))*u__0(t__0,t__1,x))*(D[2](u__0)(t__0,t__1,x)+D[1](u__1)(t__0,t__1,x))+2*((1+1/2*u__0(t__0,t__1,x)^2)*(e__0(t__0,t__1,x)+P__0(t__0,t__1,x))*u__2(t__0,t__1,x)+((1+1/2*u__0(t__0,t__1,x)^2)*(e__1(t__0,t__1,x)+P__1(t__0,t__1,x))+u__0(t__0,t__1,x)*u__1(t__0,t__1,x)*(e__0(t__0,t__1,x)+P__0(t__0,t__1,x)))*u__1(t__0,t__1,x)+((1+1/2*u__0(t__0,t__1,x)^2)*(e__2(t__0,t__1,x)+P__2(t__0,t__1,x))+u__0(t__0,t__1,x)*u__1(t__0,t__1,x)*(e__1(t__0,t__1,x)+P__1(t__0,t__1,x))+(u__0(t__0,t__1,x)*u__2(t__0,t__1,x)+1/2*u__1(t__0,t__1,x)^2)*(e__0(t__0,t__1,x)+P__0(t__0,t__1,x)))*u__0(t__0,t__1,x))*D[1](u__0)(t__0,t__1,x)+(1+1/2*u__0(t__0,t__1,x)^2)^2*(D[2](e__1)(t__0,t__1,x)+D[1](e__2)(t__0,t__1,x)+D[2](P__1)(t__0,t__1,x)+D[1](P__2)(t__0,t__1,x))+2*(1+1/2*u__0(t__0,t__1,x)^2)*u__0(t__0,t__1,x)*u__1(t__0,t__1,x)*(D[2](e__0)(t__0,t__1,x)+D[1](e__1)(t__0,t__1,x)+D[2](P__0)(t__0,t__1,x)+D[1](P__1)(t__0,t__1,x))+(2*(1+1/2*u__0(t__0,t__1,x)^2)*(u__0(t__0,t__1,x)*u__2(t__0,t__1,x)+1/2*u__1(t__0,t__1,x)^2)+u__0(t__0,t__1,x)^2*u__1(t__0,t__1,x)^2)*(D[1](e__0)(t__0,t__1,x)+D[1](P__0)(t__0,t__1,x))+2*(1+1/2*u__0(t__0,t__1,x)^2)*(e__0(t__0,t__1,x)+P__0(t__0,t__1,x))*u__0(t__0,t__1,x)^2*D[3](u__2)(t__0,t__1,x)+2*(2*(1+1/2*u__0(t__0,t__1,x)^2)*(e__0(t__0,t__1,x)+P__0(t__0,t__1,x))*u__0(t__0,t__1,x)*u__1(t__0,t__1,x)+((1+1/2*u__0(t__0,t__1,x)^2)*(e__1(t__0,t__1,x)+P__1(t__0,t__1,x))+u__0(t__0,t__1,x)*u__1(t__0,t__1,x)*(e__0(t__0,t__1,x)+P__0(t__0,t__1,x)))*u__0(t__0,t__1,x)^2)*D[3](u__1)(t__0,t__1,x)+2*((1+1/2*u__0(t__0,t__1,x)^2)*(e__0(t__0,t__1,x)+P__0(t__0,t__1,x))*(2*u__0(t__0,t__1,x)*u__2(t__0,t__1,x)+u__1(t__0,t__1,x)^2)+2*((1+1/2*u__0(t__0,t__1,x)^2)*(e__1(t__0,t__1,x)+P__1(t__0,t__1,x))+u__0(t__0,t__1,x)*u__1(t__0,t__1,x)*(e__0(t__0,t__1,x)+P__0(t__0,t__1,x)))*u__0(t__0,t__1,x)*u__1(t__0,t__1,x)+((1+1/2*u__0(t__0,t__1,x)^2)*(e__2(t__0,t__1,x)+P__2(t__0,t__1,x))+u__0(t__0,t__1,x)*u__1(t__0,t__1,x)*(e__1(t__0,t__1,x)+P__1(t__0,t__1,x))+(u__0(t__0,t__1,x)*u__2(t__0,t__1,x)+1/2*u__1(t__0,t__1,x)^2)*(e__0(t__0,t__1,x)+P__0(t__0,t__1,x)))*u__0(t__0,t__1,x)^2)*D[3](u__0)(t__0,t__1,x)+(1+1/2*u__0(t__0,t__1,x)^2)^2*(D[3](e__0)(t__0,t__1,x)+D[3](P__0)(t__0,t__1,x))*u__2(t__0,t__1,x)+((1+1/2*u__0(t__0,t__1,x)^2)^2*(D[3](e__1)(t__0,t__1,x)+D[3](P__1)(t__0,t__1,x))+2*(1+1/2*u__0(t__0,t__1,x)^2)*u__0(t__0,t__1,x)*u__1(t__0,t__1,x)*(D[3](e__0)(t__0,t__1,x)+D[3](P__0)(t__0,t__1,x)))*u__1(t__0,t__1,x)+((1+1/2*u__0(t__0,t__1,x)^2)^2*(D[3](e__2)(t__0,t__1,x)+D[3](P__2)(t__0,t__1,x))+2*(1+1/2*u__0(t__0,t__1,x)^2)*u__0(t__0,t__1,x)*u__1(t__0,t__1,x)*(D[3](e__1)(t__0,t__1,x)+D[3](P__1)(t__0,t__1,x))+(2*(1+1/2*u__0(t__0,t__1,x)^2)*(u__0(t__0,t__1,x)*u__2(t__0,t__1,x)+1/2*u__1(t__0,t__1,x)^2)+u__0(t__0,t__1,x)^2*u__1(t__0,t__1,x)^2)*(D[3](e__0)(t__0,t__1,x)+D[3](P__0)(t__0,t__1,x)))*u__0(t__0,t__1,x)+(1+1/2*u__0(t__0,t__1,x)^2)^2*(e__0(t__0,t__1,x)+P__0(t__0,t__1,x))*D[3](u__2)(t__0,t__1,x)+((1+1/2*u__0(t__0,t__1,x)^2)^2*(e__1(t__0,t__1,x)+P__1(t__0,t__1,x))+2*(1+1/2*u__0(t__0,t__1,x)^2)*(e__0(t__0,t__1,x)+P__0(t__0,t__1,x))*u__0(t__0,t__1,x)*u__1(t__0,t__1,x))*D[3](u__1)(t__0,t__1,x)+((1+1/2*u__0(t__0,t__1,x)^2)^2*(e__2(t__0,t__1,x)+P__2(t__0,t__1,x))+2*(1+1/2*u__0(t__0,t__1,x)^2)*u__0(t__0,t__1,x)*u__1(t__0,t__1,x)*(e__1(t__0,t__1,x)+P__1(t__0,t__1,x))+(2*(1+1/2*u__0(t__0,t__1,x)^2)*(u__0(t__0,t__1,x)*u__2(t__0,t__1,x)+1/2*u__1(t__0,t__1,x)^2)+u__0(t__0,t__1,x)^2*u__1(t__0,t__1,x)^2)*(e__0(t__0,t__1,x)+P__0(t__0,t__1,x)))*D[3](u__0)(t__0,t__1,x)-D[2](P__1)(t__0,t__1,x)-D[1](P__2)(t__0,t__1,x) = (1+1/2*u__0(t__0,t__1,x)^2)*n__0(t__0,t__1,x)*AA*D[3](n__0)(t__0,t__1,x)*u__2(t__0,t__1,x)+((1+1/2*u__0(t__0,t__1,x)^2)*n__0(t__0,t__1,x)*AA*(D[3](n__1)(t__0,t__1,x)+d1*d2*D[3,3,3](n__0)(t__0,t__1,x))+((1+1/2*u__0(t__0,t__1,x)^2)*n__1(t__0,t__1,x)+u__0(t__0,t__1,x)*u__1(t__0,t__1,x)*n__0(t__0,t__1,x))*AA*D[3](n__0)(t__0,t__1,x))*u__1(t__0,t__1,x)+((1+1/2*u__0(t__0,t__1,x)^2)*n__0(t__0,t__1,x)*AA*(D[3](n__2)(t__0,t__1,x)+d1*d2*D[3,3,3](n__1)(t__0,t__1,x))+((1+1/2*u__0(t__0,t__1,x)^2)*n__1(t__0,t__1,x)+u__0(t__0,t__1,x)*u__1(t__0,t__1,x)*n__0(t__0,t__1,x))*AA*(D[3](n__1)(t__0,t__1,x)+d1*d2*D[3,3,3](n__0)(t__0,t__1,x))+((1+1/2*u__0(t__0,t__1,x)^2)*n__2(t__0,t__1,x)+u__0(t__0,t__1,x)*u__1(t__0,t__1,x)*n__1(t__0,t__1,x)+(u__0(t__0,t__1,x)*u__2(t__0,t__1,x)+1/2*u__1(t__0,t__1,x)^2)*n__0(t__0,t__1,x))*AA*D[3](n__0)(t__0,t__1,x))*u__0(t__0,t__1,x), (1+1/2*u__0(t__0,t__1,x)^2)^2*(e__0(t__0,t__1,x)+P__0(t__0,t__1,x))*(D[2](u__1)(t__0,t__1,x)+D[1](u__2)(t__0,t__1,x)+u__0(t__0,t__1,x)*D[3](u__2)(t__0,t__1,x)+u__1(t__0,t__1,x)*D[3](u__1)(t__0,t__1,x)+u__2(t__0,t__1,x)*D[3](u__0)(t__0,t__1,x))+((1+1/2*u__0(t__0,t__1,x)^2)^2*(e__1(t__0,t__1,x)+P__1(t__0,t__1,x))+2*(1+1/2*u__0(t__0,t__1,x)^2)*(e__0(t__0,t__1,x)+P__0(t__0,t__1,x))*u__0(t__0,t__1,x)*u__1(t__0,t__1,x))*(D[2](u__0)(t__0,t__1,x)+D[1](u__1)(t__0,t__1,x)+u__0(t__0,t__1,x)*D[3](u__1)(t__0,t__1,x)+u__1(t__0,t__1,x)*D[3](u__0)(t__0,t__1,x))+((1+1/2*u__0(t__0,t__1,x)^2)^2*(e__2(t__0,t__1,x)+P__2(t__0,t__1,x))+2*(1+1/2*u__0(t__0,t__1,x)^2)*u__0(t__0,t__1,x)*u__1(t__0,t__1,x)*(e__1(t__0,t__1,x)+P__1(t__0,t__1,x))+(2*(1+1/2*u__0(t__0,t__1,x)^2)*(u__0(t__0,t__1,x)*u__2(t__0,t__1,x)+1/2*u__1(t__0,t__1,x)^2)+u__0(t__0,t__1,x)^2*u__1(t__0,t__1,x)^2)*(e__0(t__0,t__1,x)+P__0(t__0,t__1,x)))*(D[1](u__0)(t__0,t__1,x)+u__0(t__0,t__1,x)*D[3](u__0)(t__0,t__1,x)) = -u__0(t__0,t__1,x)*(D[2](P__1)(t__0,t__1,x)+D[1](P__2)(t__0,t__1,x))-u__1(t__0,t__1,x)*(D[2](P__0)(t__0,t__1,x)+D[1](P__1)(t__0,t__1,x))-u__2(t__0,t__1,x)*D[1](P__0)(t__0,t__1,x)-D[3](P__2)(t__0,t__1,x)+n__0(t__0,t__1,x)*ee*(1+1/2*u__0(t__0,t__1,x)^2)*(AA/ee*(D[3](n__2)(t__0,t__1,x)+d1*d2*D[3,3,3](n__1)(t__0,t__1,x))-u__0(t__0,t__1,x)^2*AA/ee*(D[3](n__2)(t__0,t__1,x)+d1*d2*D[3,3,3](n__1)(t__0,t__1,x))-2*u__0(t__0,t__1,x)*u__1(t__0,t__1,x)*AA/ee*(D[3](n__1)(t__0,t__1,x)+d1*d2*D[3,3,3](n__0)(t__0,t__1,x))-(2*u__0(t__0,t__1,x)*u__2(t__0,t__1,x)+u__1(t__0,t__1,x)^2)*AA/ee*D[3](n__0)(t__0,t__1,x))+(n__0(t__0,t__1,x)*ee*u__0(t__0,t__1,x)*u__1(t__0,t__1,x)+n__1(t__0,t__1,x)*ee*(1+1/2*u__0(t__0,t__1,x)^2))*(AA/ee*(D[3](n__1)(t__0,t__1,x)+d1*d2*D[3,3,3](n__0)(t__0,t__1,x))-u__0(t__0,t__1,x)^2*AA/ee*(D[3](n__1)(t__0,t__1,x)+d1*d2*D[3,3,3](n__0)(t__0,t__1,x))-2*u__0(t__0,t__1,x)*u__1(t__0,t__1,x)*AA/ee*D[3](n__0)(t__0,t__1,x))+(n__0(t__0,t__1,x)*ee*(u__0(t__0,t__1,x)*u__2(t__0,t__1,x)+1/2*u__1(t__0,t__1,x)^2)+n__1(t__0,t__1,x)*ee*u__0(t__0,t__1,x)*u__1(t__0,t__1,x)+n__2(t__0,t__1,x)*ee*(1+1/2*u__0(t__0,t__1,x)^2))*(AA/ee*D[3](n__0)(t__0,t__1,x)-u__0(t__0,t__1,x)^2*AA/ee*D[3](n__0)(t__0,t__1,x))]],
label="2nd-Order Dissipationless Code Generation"):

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
PDEs := [
diff(Gamma(t,x)*n(t,x),t) + diff(Gamma(t,x)*n(t,x)*u(t,x),x) = 0,
diff(Gamma(t,x)^2*(e(t,x)+P(t,x)),t) +
  diff(Gamma(t,x)^2*(e(t,x)+P(t,x))*u(t,x),x) - diff(P(t,x),t) =
  Gamma(t,x)*n(t,x)*ee*E(t,x)*u(t,x),
Gamma(t,x)^2*(e(t,x)+P(t,x))*(diff(u(t,x),t) + u(t,x)*diff(u(t,x),x)) =
  -(u(t,x)*diff(P(t,x),t) + diff(P(t,x),x)) + n(t,x)*ee*Gamma(t,x)*(E(t,x) +
  u(t,x)*B(t,x) - u(t,x)^2*E(t,x))
]:
PDEs := eval(PDEs,
  {Gamma = ((t,x) -> 1+1/2*u(t,x)^2),
  B=0, E=((t,x) -> AA/ee*(diff(n(t,x),x) +
  epsilon*d1*d2*diff(n(t,x),x,x,x)))}):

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

Graphene:-Graphene(2, 't_num'=2):
pdes := %:

# Equilibrium Solution
eval(pdes, {
  n__0 = ((t0,t1,x) -> n0),
  P__0 = ((t0,t1,x) -> P0),
  e__0 = ((t0,t1,x) -> e0),
  u__0 = 0
}):

## First-order
# Solutions
eval(%, {
  n__1 = ((t0,t1,x) -> n0/(e0+P0)*e__1(t0,t1,x)),
  u__1 = ((t0,t1,x) -> v0/(e0+P0)*e__1(t0,t1,x))
}):

# Travelling wave solutions
eval(%, {
  P__1 = ((t0,t1,x) -> P1(x-v0*t0-v1*t1)),
  e__1 = ((t0,t1,x) -> e1(x-v0*t0-v1*t1)),
  P__2 = ((t0,t1,x) -> P2(x-v0*t0-v1*t1)),
  e__2 = ((t0,t1,x) -> e2(x-v0*t0-v1*t1)),
  u__2 = ((t0,t1,x) -> u2(x-v0*t0-v1*t1)),
  n__2 = ((t0,t1,x) -> n2(x-v0*t0-v1*t1))
}):

# Dirac solution
eval(%, {
  e0 = P0*d,
  e1 = ((phi) -> P1(phi)*d),
  e2 = ((phi) -> P2(phi)*d)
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
-AA*n0*d*%[1] + v0*d*%[3] + %[2]:
eval(%, {
  v0 = 1/sqrt(d)*sqrt(1-d*AA*n0^2/P0/(d+1))
}):

# Simplify
expand(%):
simplify(%):
%/(-2)*(d+1)^3*P0^3:#/sqrt(d)/sqrt((P0*(d+1)-d*AA*n0^2)/P0/(d+1)):
eval(%, P1 = (x->(d+1)/d/n0*P0*n1(x))):
result := subs((-sqrt((P0*(d+1)-d*AA*n0^2)/P0/(d+1))*t__0+(-t__1*v1 +
  x)*sqrt(d))/sqrt(d)=X,%):
expand(lhs(%)):
result := simplify(%):

## Cleaner form of solution
1/2*AA*v0*d*(d+1)^3*P0^3*n0*d1*d2*D[1,1,1](n1)(X) +
  v0^2*P0^4*(d+1)^4*d*v1*D(n1)(X)/n0 +
  v0*(d+1)^2*P0^2/d/n0^2*(AA^2*n0^4*d^2/2+1/2*AA*P0*n0^2*d*(3*d-4)*(d+1)+P0^2*(d+1)*(1-d^2))*n1(X)*D(n1)(X):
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
#0 = -c*D(f)(x) + N*D[1,1,1](f)(x) -M*f(x)*D(f)(x):
#eval(%,f = (x -> -3/M*c*sech(sqrt(c)/2*x/sqrt(N))^2)):

# Generate solution
c := -v0^2*P0^4*(d+1)^4*d*v1/n0:
N := 1/2*AA*v0*d*(d+1)^3*P0^3*n0*d1*d2:
M := -v0*(d+1)^2*P0^2/d/n0^2*(AA^2*n0^4*d^2/2+1/2*AA*P0*n0^2*d*(3*d-4)*(d+1)+P0^2*(d+1)*(1-d^2)):
sol := -3/M*c*sech(sqrt(c)/2*X/sqrt(N))^2:

# Verify solution
odetest(n1(X) = sol, compat):
CodeTools:-Test(%, 0, label="Verify Soliton Solution", quiet=true):

# Show soliton
print(`Soliton Solution`):
print(sol):

