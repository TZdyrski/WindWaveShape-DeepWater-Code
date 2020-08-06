#!/home/tzdyrski/bin/maple -q

#m := k^2:
#K := EllipticK(k):
#
#k:= 0.8:
#
#(-2*(2*JacobiCN(u,k)*JacobiDN(u,k)*JacobiSN(u,k)*(m^2-m+1)*EllipticE(JacobiSN(u,k),k)+2*m*(m^2-m+1)*JacobiSN(u,k)^4-(1+m)*(2*m^2-3*m+2)*JacobiSN(u,k)^2
#-JacobiCN(u,k)*JacobiDN(u,k)*u*(m-1)*(m-2)*JacobiSN(u,k)+(m-1)^2)*EllipticK(k)*m*(JacobiCN(u,k)^2)^(1/2)*(JacobiDN(u,k)^2)^(1/2)*((m-1)*(m-2)*EllipticK(k)-2*EllipticE(k)*(m^2-m+1))*JacobiSN(
#u,k)-3*JacobiDN(u,k)*JacobiCN(u,k)*JacobiSN(u,k)*((m-1)^2*(2*m^4-4*m^3+11*m^2-6*m+4)*EllipticK(k)^2+2*(m-1)*(2*m^2-3*m+4)*(m^2-m+1)*EllipticE(k)*EllipticK(k)+4
#*EllipticE(k)^2*(m^2-m+1)^2)*EllipticE(JacobiSN(u,k),k)^2+2*(2*(1-m)*JacobiDN(u,k)*EllipticK(k)*JacobiCN(u,k)*((m-1)*(m-2)*EllipticK(k)-2*EllipticE(k)*(m^2-m+1))*(m^2-m+1)*JacobiSN(u,k)*EllipticF(
#JacobiSN(u,k),k)+2*EllipticK(k)*m^2*((m-1)*(m-2)*EllipticK(k)-2*EllipticE(k)*(m^2-m+1))*(m^2-m+1)*JacobiSN(u,k)^6-m*((6*m^6-22*m^5+57*m^4-92*m^3+83*m^2-48*m+16)*EllipticK(k)^2+2*(m-2)*(m^2-
#m+1)*(4*m^2-7*m+7)*EllipticE(k)*EllipticK(k)+12*EllipticE(k)^2*(m^2-m+1)^2)*JacobiSN(u,k)^4+((29*m^2-32*m+6*m^7-21*m^6+47*m^5-56*m^4+15*m^3+12)*EllipticK(k)^2+2*(6*m^6-20*m^5+34*m^4-24*m^3-\
#11*m^2+25*m-12)*EllipticE(k)*EllipticK(k)+6*EllipticE(k)^2*(2*m^2-3*m+2)*(m+1)*(m^2-m+1))*JacobiSN(u,k)^2+u*(m-1)*JacobiDN(u,k)*JacobiCN(u,k)*(m-2)*((3*m^4-7*m^3+11*m^2-11*m+4)*
#EllipticK(k)^2+2*EllipticE(k)*(m^3-3*m^2+9*m-5)*EllipticK(k)+6*EllipticE(k)^2*(m^2-m+1))*JacobiSN(u,k)-3*(m-1)^2*((m^4-3*m^3+6*m^2-6*m+2)*EllipticK(k)^2+2*EllipticE(k)*(m^3-2*m^2+4*m-2)*
#EllipticK(k)+2*EllipticE(k)^2*(m^2-m+1)))*EllipticE(JacobiSN(u,k),k)+2*(m-1)*EllipticK(k)*((m-1)*(m-2)*EllipticK(k)-2*EllipticE(k)*(m^2-m+1))*(-m*(2*m^2-2*m+2)*JacobiSN(u,k)^4+(2*m^3-m^2-m+2)
#*JacobiSN(u,k)^2+JacobiCN(u,k)*JacobiDN(u,k)*u*(m-1)*(m-2)*JacobiSN(u,k)-(m-1)^2)*EllipticF(JacobiSN(u,k),k)-2*u*(m-1)*EllipticK(k)*m^2*((m^2-3*m+2)*EllipticK(k)-2*EllipticE(k)*(m^2-m+1))
#*(m-2)*JacobiSN(u,k)^6+4*JacobiDN(u,k)*EllipticK(k)*m^2*JacobiCN(u,k)*((m-1)*(m-2)*EllipticK(k)-2*EllipticE(k)*(m^2-m+1))*(m^2-m+1)*JacobiSN(u,k)^5+6*u*(m-1)*((m^2+2)*(m-1)^2*EllipticK(k)^2
#-2*(m-1)*(m-2)*EllipticE(k)*EllipticK(k)+2*EllipticE(k)^2*(m^2-m+1))*m*(m-2)*JacobiSN(u,k)^4-JacobiDN(u,k)*m*JacobiCN(u,k)*((6*m^6-20*m^5+49*m^4-84*m^3+87*m^2-58*m+20)*EllipticK(k)^2+
#2*(2*m^3-13*m^2+23*m-16)*(m^2-m+1)*EllipticE(k)*EllipticK(k)+12*EllipticE(k)^2*(m^2-m+1)^2)*JacobiSN(u,k)^3-u*(m-1)*((6*m^6-23*m^5+30*m^4-13*m^3-20*m^2+36*m-16)*EllipticK(k)^2+2*(2*m^4-4*
#m^3+3*m^2+11*m-10)*(m-2)*EllipticE(k)*EllipticK(k)+6*(2*m^4+m^3-5*m^2+4*m-4)*EllipticE(k)^2)*JacobiSN(u,k)^2-1/4*JacobiDN(u,k)*((m-1)*(3*(2*u^2-9)*m^5+(-40*u^2+49)*m^4+2*(51*u^2-20)*m^3+2*(-\
#62*u^2+28)*m^2+2*(36*u^2-28)*m-16*u^2+36)*EllipticK(k)^2+2*(6*m^6+4*(u^2-4)*m^5+(-38*u^2+27)*m^4+(124*u^2-37)*m^3+2*(-91*u^2+42)*m^2+2*(62*u^2-35)*m-32*u^2+24)*EllipticE(k)*EllipticK(k)+6*(
#7*(2*u^2+1)*m^4-9*(4*u^2+1)*m^3+2*(19*u^2-2)*m^2+2*(-12*u^2+5)*m+8*u^2-2)*EllipticE(k)^2)*JacobiCN(u,k)*JacobiSN(u,k)+u*(m-1)^2*((3*m^4-13*m^3+22*m^2-20*m+8)*EllipticK(k)^2+2*
#EllipticE(k)*(m^3-8*m^2+14*m-10)*EllipticK(k)+6*(3*m^2-m+2)*EllipticE(k)^2)):
#
#plot(%, u=-K..K):
#print(%):
#quit:


m := k^2:

E := EllipticE(k):
K := EllipticK(k):

y1homA := (u -> JacobiCN(u,k)*JacobiDN(u,k)*JacobiSN(u,k)):
y1homB := (u ->
-8/(m-1)^2*(2*JacobiCN(u,k)*JacobiDN(u,k)*JacobiSN(u,k)*(m^2-m+1)*EllipticE(JacobiSN(u,k),k)+2*m*(m^2-m+1)*JacobiSN(u,k)^4+(-2*m^3+m^2+m-2)*JacobiSN(u,k)^2
-JacobiCN(u,k)*JacobiDN(u,k)*u*(m-1)*(m-2)*JacobiSN(u,k)+m^2-2*m+1)
):
y1homC := (u -> JacobiSN(u,k)*
                (-2*JacobiSN(u,k)*(JacobiCN(u,k)^2)^(1/2)*(JacobiDN(u,k)^2)^(1/2)*JacobiCN(u,k)*JacobiDN(u,k)*m*(m^2-m+1)-2*JacobiCN(u,k)*JacobiDN(u,k)*(m-1)*(m^2-m+1)*EllipticF(JacobiSN(u,k),k)
                +3*m*JacobiCN(u,k)*JacobiDN(u,k)*(m+1)*EllipticE(JacobiSN(u,k),k)+2*m^2*(m^2-m+1)*JacobiSN(u,k)^5-m*(1+m)*(2-m)*(1-2*m)*JacobiSN(u,k)^3-m*(m+1)^2*JacobiSN(u,k)+u*(m-1)*JacobiCN(u,k)*
                JacobiDN(u,k)*(2*m^2+m+2))
):


f := (u ->
#        -A*Delta(tau1)*D(H)(tau1)*(
#                u*(yt+1/2*JacobiCN(u,k)^2)
#                + 1/2/m*(EllipticE(JacobiSN(u,k),k)-u*(1-m))
#        )
        -Gtilde*Delta(tau1)*B/6/C*H(tau1)^2/m*JacobiCN(u,k)*
                JacobiSN(u,k)*JacobiDN(u,k)
        +C*C1
        ):


#L1inhom__simp := (u ->
#        -A*D(H)(tau1)*(
#        -u*JacobiCN(u,k)*
#                JacobiDN(u,k)*JacobiSN(u,k)
#        +(yt+JacobiCN(u,k)^2))
#        +2*Gtilde/Delta(tau1)^2*H(tau1)*(
#                -JacobiCN(u,k)^2*JacobiDN(u,k)^2
#                +JacobiDN(u,k)^2*JacobiSN(u,k)^2
#                +m*JacobiSN(u,k)^2*JacobiCN(u,k)^2
#        )
#):
#
#f := L1inhom__simp:

compat__pde := D(H)(tau1) = -4/45*Gtilde*B/A/C*H(tau1)^2/m*(-m^2+3*m-2+2*(m^2-m+1)*E/K)/(m^2-m+2*E/K-2*E^2/K^2):
#compat__pde := D(H)(tau1) = 0:

f(u)/C:
## I forgot to do this the first time
eval(%, yt = 1/m*(1-m-E/K)):
PDEtools:-dsubs(compat__pde, %):
f := unapply(%):

W := (tau1 -> 8/Delta(tau1)):

#W := (u ->
# y1homA(u)*D(y1homB)(u)*D[1,1](y1homC(u))
#+y1homB(u)*D(y1homC)(u)*D[1,1](y1homA(u))
#+y1homC(u)*D(y1homA)(u)*D[1,1](y1homB(u))
#-y1homA(u)*D(y1homC)(u)*D[1,1](y1homB(u))
#-y1homB(u)*D(y1homA)(u)*D[1,1](y1homC(u))
#-y1homC(u)*D(y1homB)(u)*D[1,1](y1homA(u))
#)
#:
#W := (u -> 1):

# Calculate inhomogenous solution
y1inhom := -Delta(tau1)*y1homA(u)*int(f(u)*y1homB(u)/W(tau1),u)
        +Delta(tau1)*y1homB(u)*int(f(u)*y1homA(u)/W(tau1),u):
#y1inhom := Delta(tau1)*(
#         y1homA(u)*int(f(u)*(y1homB(u)*diff(y1homC(u),u)-diff(y1homB(u),u)*y1homC(u))/W(tau1),u)
#        +y1homB(u)*int(f(u)*(y1homC(u)*diff(y1homA(u),u)-diff(y1homC(u),u)*y1homA(u))/W(tau1),u)
#        +y1homC(u)*int(f(u)*(y1homA(u)*diff(y1homB(u),u)-diff(y1homA(u),u)*y1homB(u))/W(tau1),u)
#        ):

k := 0.3:
y1inhom:
eval(%, {A=1,B=1,C=1,Gtilde=1, Delta=(t->1), H=(t->1), C1=1}):
plot(%, u=-K..K):
print(%):
quit:

#f(u)*y1homB(u)/W(tau1):


(yt+JacobiCN(u,k)^2)*f(u):
eval(%, u=K) - eval(%,u=-K):
%-int(diff(yt+JacobiCN(u,k)^2,u)*f(u), u=-K..K):

eval(%, yt = 1/m*(1-m-E/K)):
eval(%, {H = (x -> H), Delta = (x -> Delta)}):
IntegrationTools:-Expand(%):
simplify(%,size):
eval(%, {H = H(tau1), Delta = Delta(tau1)}):
collect(%, C1, x ->simplify(x,size)):

eval(%, k=0.3):
print(%):
quit:




with(DEtools):

L0 := (-v1(tau1)*A+F)*DXi + B*y0(Xi)*DXi + C*DXi^3:

# Generate leading order equation
diffop2de(L0, [DXi,Xi], y0(Xi)):
# Convert to PDE
eval(%, y0 = (Xi -> y0(Xi,tau1))):
# Incorporate tau1 dependence in Xi
eval(%, Xi = Xi(tau1)):
# Compare to leading order terms in KdVB
L0eqn := convert(% = 0,D):

eval(%, {v1 = (t -> v1), Xi = (t -> Xi)}):

print(%):
quit:



m := k^2:

k := 0.8:

#-2*(2*JacobiCN(u,k)*JacobiDN(u,k)*JacobiSN(u,k)*(m^2-m+1)*EllipticE(JacobiSN(u,k),k)
#+2*m*(m^2-m+1)*JacobiSN(u,k)^4-(1+m)*(2*m^2-3*m+2)*JacobiSN(u,k)^2
#-JacobiCN(u,k)*JacobiDN(u,k)*u*(m-1)*(m-2)*JacobiSN(u,k)+(m-1)^2)*EllipticK(k)*m*(JacobiCN(u,k)^2)^(1/2)*(JacobiDN(u,k)^2)^(1/2)*((m-1)*(m-2)*EllipticK(k)-2*EllipticE(k)*(m^2-m+1))*JacobiSN(u,k)
#
#-3*JacobiDN(u,k)*JacobiCN(u,k)*JacobiSN(u,k)*((m-1)^2*(2*m^4-4*m^3+11*m^2-6*m+4)*EllipticK(k)^2+2*(m-1)*(2*m^2-3*m+4)*(m^2-m+1)*EllipticE(k)*EllipticK(k)+4*EllipticE(k)^2*(m^2-m+1)^2)*EllipticE(JacobiSN(u,k),k)^2

###

#+2*(2*(1-m)*JacobiDN(u,k)*EllipticK(k)*JacobiCN(u,k)*((m-1)*(m-2)*EllipticK(k)-2*EllipticE(k)*(m^2-m+1))*(m^2-m+1)*JacobiSN(u,k)*EllipticF( JacobiSN(u,k),k)
#+2*EllipticK(k)*m^2*((m-1)*(m-2)*EllipticK(k)-2*EllipticE(k)*(m^2-m+1))*(m^2-m+1)*JacobiSN(u,k)^6
#-m*((6*m^6-22*m^5+57*m^4-92*m^3+83*m^2-48*m+16)*EllipticK(k)^2+2*(m-2)*(m^2-m+1)*(4*m^2-7*m+7)*EllipticE(k)*EllipticK(k)+12*EllipticE(k)^2*(m^2-m+1)^2)*JacobiSN(u,k)^4
#+((29*m^2-32*m+6*m^7-21*m^6+47*m^5-56*m^4+15*m^3+12)*EllipticK(k)^2+2*(6*m^6-20*m^5+34*m^4-24*m^3-11*m^2+25*m-12)*EllipticE(k)*EllipticK(k)+6*EllipticE(k)^2*(2*m^2-3*m+2)*(m+1)*(m^2-m+1))*JacobiSN(u,k)^2
#+u*(m-1)*JacobiDN(u,k)*JacobiCN(u,k)*(m-2)*((3*m^4-7*m^3+11*m^2-11*m+4)*EllipticK(k)^2+2*EllipticE(k)*(m^3-3*m^2+9*m-5)*EllipticK(k)+6*EllipticE(k)^2*(m^2-m+1))*JacobiSN(u,k)
#-3*(m-1)^2*((m^4-3*m^3+6*m^2-6*m+2)*EllipticK(k)^2+2*EllipticE(k)*(m^3-2*m^2+4*m-2)*EllipticK(k)+2*EllipticE(k)^2*(m^2-m+1)))*EllipticE(JacobiSN(u,k),k)


#+2*(m-1)*EllipticK(k)*((m-1)*(m-2)*EllipticK(k)-2*EllipticE(k)*(m^2-m+1))*(-m*(2*m^2-2*m+2)*JacobiSN(u,k)^4+(2*m^3-m^2-m+2)*JacobiSN(u,k)^2+JacobiCN(u,k)*JacobiDN(u,k)*u*(m-1)*(m-2)*JacobiSN(u,k)-(m-1)^2)*EllipticF(JacobiSN(u,k),k)
#
#-2*u*(m-1)*EllipticK(k)*m^2*((m^2-3*m+2)*EllipticK(k)-2*EllipticE(k)*(m^2-m+1))*(m-2)*JacobiSN(u,k)^6
#
#+4*JacobiDN(u,k)*EllipticK(k)*m^2*JacobiCN(u,k)*((m-1)*(m-2)*EllipticK(k)-2*EllipticE(k)*(m^2-m+1))*(m^2-m+1)*JacobiSN(u,k)^5
#
#+6*u*(m-1)*((m^2+2)*(m-1)^2*EllipticK(k)^2-2*(m-1)*(m-2)*EllipticE(k)*EllipticK(k)+2*EllipticE(k)^2*(m^2-m+1))*m*(m-2)*JacobiSN(u,k)^4
#
#-JacobiDN(u,k)*m*JacobiCN(u,k)*((6*m^6-20*m^5+49*m^4-84*m^3+87*m^2-58*m+20)*EllipticK(k)^2+2*(2*m^3-13*m^2+23*m-16)*(m^2-m+1)*EllipticE(k)*EllipticK(k)+12*EllipticE(k)^2*(m^2-m+1)^2)*JacobiSN(u,k)^3
#
#-u*(m-1)*((6*m^6-23*m^5+30*m^4-13*m^3-20*m^2+36*m-16)*EllipticK(k)^2+2*(2*m^4-4*m^3+3*m^2+11*m-10)*(m-2)*EllipticE(k)*EllipticK(k)+6*(2*m^4+m^3-5*m^2+4*m-4)*EllipticE(k)^2)*JacobiSN(u,k)^2
#
#-1/4*JacobiDN(u,k)*((m-1)*(3*(2*u^2-9)*m^5+(-40*u^2+49)*m^4+2*(51*u^2-20)*m^3+2*(-\ 62*u^2+28)*m^2+2*(36*u^2-28)*m-16*u^2+36)*EllipticK(k)^2+2*(6*m^6+4*(u^2-4)*m^5+(-38*u^2+27)*m^4+(124*u^2-37)*m^3+2*(-91*u^2+42)*m^2+2*(62*u^2-35)*m-32*u^2+24)*EllipticE(k)*EllipticK(k)+6*( 7*(2*u^2+1)*m^4-9*(4*u^2+1)*m^3+2*(19*u^2-2)*m^2+2*(-12*u^2+5)*m+8*u^2-2)*EllipticE(k)^2)*JacobiCN(u,k)*JacobiSN(u,k)
#
#+u*(m-1)^2*((3*m^4-13*m^3+22*m^2-20*m+8)*EllipticK(k)^2+2*EllipticE(k)*(m^3-8*m^2+14*m-10)*EllipticK(k)+6*(3*m^2-m+2)*EllipticE(k)^2)
:

C1*JacobiCN(u,k)*JacobiDN(u,k)*JacobiSN(u,k)
        +C2*(2*JacobiCN(u,k)*JacobiDN(u,k)*JacobiSN(u,k)*(m^2-m+1)*EllipticE(JacobiSN(u,k),k)+2*m*(m^2-m+1)*JacobiSN(u,k)^4+(-2*m^3+m^2+m-2)*JacobiSN(u,k)^2
                -JacobiCN(u,k)*JacobiDN(u,k)*u*(m-1)*(m-2)*JacobiSN(u,k)+m^2-2*m+1)
        +C3*JacobiSN(u,k)*
                (-2*JacobiSN(u,k)*(JacobiCN(u,k)^2)^(1/2)*(JacobiDN(u,k)^2)^(1/2)*JacobiCN(u,k)*JacobiDN(u,k)*m*(m^2-m+1)-2*JacobiCN(u,k)*JacobiDN(u,k)*(m-1)*(m^2-m+1)*EllipticF(JacobiSN(u,k),k)
                +3*m*JacobiCN(u,k)*JacobiDN(u,k)*(m+1)*EllipticE(JacobiSN(u,k),k)+2*m^2*(m^2-m+1)*JacobiSN(u,k)^5-m*(1+m)*(2-m)*(1-2*m)*JacobiSN(u,k)^3-m*(m+1)^2*JacobiSN(u,k)+u*(m-1)*JacobiCN(u,k)*
                JacobiDN(u,k)*(2*m^2+m+2))
:
:
eval(%, {C1=0, C2=-2.7, C3=1}):

f :=
-u*JacobiCN(u,k)*JacobiDN(u,k)*JacobiSN(u,k)
-JacobiCN(u,k)^2*JacobiDN(u,k)^2 +JacobiDN(u,k)^2*JacobiSN(u,k)^2 +m*JacobiSN(u,k)^2*JacobiCN(u,k)^2
:


plot(%, u=-EllipticK(k)..EllipticK(k)):
print(%):
quit:

m := k^2:

E := EllipticE(k):
K := EllipticK(k):

y1homA := (u -> JacobiCN(u,k)*JacobiDN(u,k)*JacobiSN(u,k)):
y1homB := (u ->
-8/(m-1)^2*(2*JacobiCN(u,k)*JacobiDN(u,k)*JacobiSN(u,k)*(m^2-m+1)*EllipticE(JacobiSN(u,k),k)+2*m*(m^2-m+1)*JacobiSN(u,k)^4+(-2*m^3+m^2+m-2)*JacobiSN(u,k)^2
-JacobiCN(u,k)*JacobiDN(u,k)*u*(m-1)*(m-2)*JacobiSN(u,k)+m^2-2*m+1)
):

f := (u ->
        -A*Delta(tau1)*D(H)(tau1)*(1/2*u*JacobiCN(u,k)^2
                +u*yt + 1/2/m*(
                        EllipticE(JacobiSN(u,k),k)-u*(1-m)))
        -Gtilde*Delta(tau1)*B/6/C*H(tau1)^2/m*JacobiCN(u,k)*
                JacobiSN(u,k)*JacobiDN(u,k)
        +C*C1
        ):

compat__pde := D(H)(tau1) = -4/45*Gtilde*B/A/C*H(tau1)^2/m*(-m^2+3*m-2+2*(m^2-m+1)*E/K)/(m^2-m+2*E/K-2*E^2/K^2):

f(u)/C:
## I forgot to do this the first time
#eval(%, yt = 1/m*(1-m-E/K)):
PDEtools:-dsubs(compat__pde, %):
f := unapply(%):

W := (tau1 -> 8/Delta(tau1)):

# Calculate inhomogenous solution
y1inhom := -Delta(tau1)*y1homA(u)*int(f(u)*y1homB(u)/W(tau1),u)
        +Delta(tau1)*y1homB(u)*int(f(u)*y1homA(u)/W(tau1),u):

#eval(%, {H = (x -> H), Delta = (x -> Delta)}):
#IntegrationTools:-Expand(%):
#simplify(%,size):
#eval(%, {H = H(tau1), Delta = Delta(tau1)}):
#collect(%, C1, x ->simplify(x,size)):
#lprint(%):
#quit:


y1inhom :=
-(JacobiSN(u,k)+1)*(JacobiSN(u,k)-1)*(k*JacobiSN(u,k)-1)*JacobiSN(u,k)*(-1/3*JacobiSN(u,k)*(1-JacobiSN(u,k)^2)^(1/2)*k^2*JacobiCN(u,k)*JacobiDN(u,k)*(k^4-k^2+1)*(1-JacobiSN(u,k)^2*k^2)^(1/2)+k^2*JacobiCN(u,k)*
JacobiDN(u,k)*(k-1)*(k+1)*(k^2-2)*int(JacobiSN(u,k)*u*JacobiCN(u,k)*JacobiDN(u,k),u)-1/3*JacobiCN(u,k)*JacobiDN(u,k)*(k-1)*(k+1)*(k^4-k^2+1)*EllipticF(JacobiSN(u,k),k)+2*JacobiDN(u,k)*(k^2-1/2)*JacobiCN(u,k)*
EllipticE(JacobiSN(u,k),k)-2/3*JacobiSN(u,k)*k^2*JacobiDN(u,k)^2*(k^4-k^2+1)*JacobiCN(u,k)^2-1/2*(k+1)*JacobiDN(u,k)*u*(k-1)*((k^4-2*k^2)*JacobiSN(u,k)^2-2/3*k^4-4/3*k^2+4/3)*JacobiCN(u,k)+((k^6-k^4+k^2)*
JacobiSN(u,k)^4+(-k^6+1/2*k^4+1/2*k^2-1)*JacobiSN(u,k)^2+1/2*k^4-k^2+1/2)*JacobiSN(u,k)*k^2)*Delta(tau1)^2*((k^4-k^2)*EllipticK(k)^2+2*EllipticE(k)*EllipticK(k)-2*EllipticE(k)^2)*(k*JacobiSN(u,k)+1)/k^2/(k^2-1)^
2/(k^4*EllipticK(k)^2-k^2*EllipticK(k)^2-2*EllipticE(k)^2+2*EllipticE(k)*EllipticK(k))/(k^2*JacobiSN(u,k)^4-JacobiSN(u,k)^2*k^2-JacobiSN(u,k)^2+1)*C1-2/15*(k*JacobiSN(u,k)-1)*Delta(tau1)^3*(-4/3*(k^4-3/2*k^2+1)*
EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^4*(k^2+1)*JacobiCN(u,k)*JacobiDN(u,k)*int(JacobiCN(u,k)^2*JacobiSN(u,k)^2*u,u)+2/3*EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+
3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^4*(k+1)^2*(k-1)^2*JacobiCN(u,k)*JacobiDN(u,k)*int(JacobiCN(u,k)^2*u,u)+2/3*EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+
1))*k^2*(k+1)^2*(k-1)^2*JacobiCN(u,k)*JacobiDN(u,k)*int(EllipticE(JacobiSN(u,k),k),u)+8/3*(k^4-k^2+1)*(-1/2+(yt+1/2)*k^2)*EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k
^4*JacobiCN(u,k)*JacobiDN(u,k)*int(JacobiSN(u,k)^4*u,u)-4/3*(k^4-3/2*k^2+1)*EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^2*(k^2+1)*JacobiCN(u,k)*JacobiDN(u,k)*int(
JacobiSN(u,k)^2*EllipticE(JacobiSN(u,k),k),u)-5/2*JacobiSN(u,k)*(k^2-2)*k^4*(k+1)*(k-1)*JacobiCN(u,k)*((-1/2*k^4+1/2*k^2)*EllipticK(k)^2-EllipticE(k)*EllipticK(k)+EllipticE(k)^2)*JacobiDN(u,k)*int(JacobiCN(u,k)^
2*JacobiSN(u,k)^2*JacobiDN(u,k)^2*u,u)+1/2*(k+1)^2*(k-1)^2*JacobiCN(u,k)*(k^4*((-1/2*k^4+1/2*k^2)*EllipticK(k)^2-EllipticE(k)*EllipticK(k)+EllipticE(k)^2)*JacobiCN(u,k)^2-2/3*k^4*(k+1)*((-1/2+(yt+1/4)*u^2)*k^2+1
/4+(-2*yt-1/2)*u^2)*(k-1)*EllipticK(k)^2+4/3*(u^2*(yt+1/2)*k^8-u^2*(yt+1)*k^6+(1/2+(yt+5/4)*u^2)*k^4+(-3/2*u^2-1/4)*k^2+u^2)*EllipticE(k)*EllipticK(k)-1/3*EllipticE(k)^2*((u^2+2)*k^4+(-4*u^2-1)*k^2+4*u^2))*
JacobiDN(u,k)*JacobiSN(u,k)+k^4*((k^6-k^4+k^2)*JacobiCN(u,k)^2-3/8*k^2-11/12-23/12*k^6+13/8*k^4)*JacobiCN(u,k)*((-1/2*k^4+1/2*k^2)*EllipticK(k)^2-EllipticE(k)*EllipticK(k)+EllipticE(k)^2)*JacobiDN(u,k)*JacobiSN(
u,k)^5-k^2*JacobiCN(u,k)*((-1/2*k^4+1/2*k^2)*EllipticK(k)^2-EllipticE(k)*EllipticK(k)+EllipticE(k)^2)*JacobiDN(u,k)*((k^8-1/2*k^6-1/2*k^4+k^2)*JacobiCN(u,k)^2-2/3*k^8-7/12*k^6+8/3*k^4-25/12*k^2+1/3)*JacobiSN(u,k
)^3+5/6*(k^4-k^2+1)*k^6*JacobiCN(u,k)*((-1/2*k^4+1/2*k^2)*EllipticK(k)^2-EllipticE(k)*EllipticK(k)+EllipticE(k)^2)*JacobiDN(u,k)*JacobiSN(u,k)^7+1/9*EllipticK(k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(
k^4-k^2+1))*(k+1)*(k-1)*((-2*k^6+2*k^4-2*k^2)*JacobiSN(u,k)^4+(2*k^6-k^4-k^2+2)*JacobiSN(u,k)^2+JacobiCN(u,k)*JacobiDN(u,k)*u*(k-1)*(k+1)*(k^2-2)*JacobiSN(u,k)-k^4+2*k^2-1)*EllipticF(JacobiSN(u,k),k)-2/3*(((-1/2
*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*EllipticK(k)*k^2*JacobiSN(u,k)^2+(-1/2*k^8+4/3*k^6-13/6*k^4+5/3*k^2-1/3)*EllipticK(k)^2+EllipticE(k)*(-2/3*k^6-2/3)*EllipticK(k)+EllipticE(k)^2*(k^4-k^2+1))
*(k^4-k^2+1)*JacobiSN(u,k)*JacobiCN(u,k)*JacobiDN(u,k)*EllipticE(JacobiSN(u,k),k)^2-8/3*(-1/2+(yt+1/2)*k^2)*EllipticK(k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^2*(JacobiCN(u,k)*JacobiDN(u
,k)*JacobiSN(u,k)*(k^4-k^2+1)*EllipticE(JacobiSN(u,k),k)+(k^6-k^4+k^2)*JacobiSN(u,k)^4+(-k^6+1/2*k^4+1/2*k^2-1)*JacobiSN(u,k)^2-1/2*JacobiCN(u,k)*JacobiDN(u,k)*u*(k-1)*(k+1)*(k^2-2)*JacobiSN(u,k)+1/2*k^4-k^2+1/2
)*int(JacobiSN(u,k)*u*JacobiCN(u,k)*JacobiDN(u,k),u)+(-2/9*(k^4-k^2+1)*EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*(k+1)*(k-1)*JacobiCN(u,k)*JacobiDN(u,k)*EllipticF(
JacobiSN(u,k),k)-2/3*(k^4-k^2+1)*EllipticK(k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^4*JacobiSN(u,k)^6-2/3*((-1/2*k^12+7/3*k^10-23/4*k^8+20/3*k^6-41/12*k^4+2/3)*EllipticK(k)^2-5/3*
EllipticE(k)*(k^4-13/10*k^2+1)*(k^2+1)*(k^4-k^2+1)*EllipticK(k)+EllipticE(k)^2*(k^4-k^2+1)^2)*k^2*JacobiSN(u,k)^4+1/3*EllipticK(k)*(k^2-2)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^2*(k+1)*(
k-1)*JacobiCN(u,k)*JacobiDN(u,k)*u*JacobiSN(u,k)^3+(((-1/2*k^4+1/2*k^2)*EllipticK(k)^2-EllipticE(k)*EllipticK(k)+EllipticE(k)^2)*(k^4-k^2+1)*JacobiDN(u,k)^2*k^4*JacobiCN(u,k)^4-2/3*((-1/2*k^4+1/2*k^2)*EllipticK(
k)^2-EllipticE(k)*EllipticK(k)+EllipticE(k)^2)*(k^4-k^2+1)*JacobiDN(u,k)^2*k^2*(k^2-1/2)*JacobiCN(u,k)^2+(7/3*k^6+2/9*k^8-55/18*k^4-2/9-1/3*k^14+14/9*k^2+19/18*k^12-14/9*k^10)*EllipticK(k)^2-4/9*(k^8+5/4*k^6-5/2
*k^4+5/4*k^2+1)*EllipticE(k)*(k^4-k^2+1)*EllipticK(k)+2/3*EllipticE(k)^2*(k^4-3/2*k^2+1)*(k^2+1)*(k^4-k^2+1))*JacobiSN(u,k)^2+2/3*(k^2-2)*((-1/2*k^8+7/6*k^6-19/12*k^4+13/12*k^2-1/6)*EllipticK(k)^2-1/3*(k^4-k^2+1
)*(k^2+5/2)*EllipticE(k)*EllipticK(k)+EllipticE(k)^2*(k^4-k^2+1))*(k+1)*(k-1)*JacobiCN(u,k)*JacobiDN(u,k)*u*JacobiSN(u,k)-1/3*((-1/2*k^8+4/3*k^6-13/6*k^4+5/3*k^2-1/3)*EllipticK(k)^2+EllipticE(k)*(-2/3*k^6-2/3)*
EllipticK(k)+EllipticE(k)^2*(k^4-k^2+1))*(k+1)^2*(k-1)^2)*EllipticE(JacobiSN(u,k),k)-4/3*(-1/2+(yt+1/2)*k^2)*EllipticK(k)*JacobiSN(u,k)*(k^2-2)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^2*(k
+1)*(k-1)*JacobiCN(u,k)*JacobiDN(u,k)*int(JacobiCN(u,k)*JacobiSN(u,k)*JacobiDN(u,k)*u^2,u)-8/3*(k^4-3/2*k^2+1)*(-1/2+(yt+1/2)*k^2)*EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-
k^2+1))*k^2*(k^2+1)*JacobiCN(u,k)*JacobiDN(u,k)*int(JacobiSN(u,k)^2*u,u)-2/3*EllipticK(k)*JacobiSN(u,k)*(k^2-2)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^4*(k+1)*(k-1)*JacobiCN(u,k)*JacobiDN
(u,k)*int(JacobiCN(u,k)^3*JacobiSN(u,k)*JacobiDN(u,k)*u^2,u)-4/3*EllipticK(k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^4*(JacobiCN(u,k)*JacobiDN(u,k)*JacobiSN(u,k)*(k^4-k^2+1)*EllipticE(
JacobiSN(u,k),k)+(k^6-k^4+k^2)*JacobiSN(u,k)^4+(-k^6+1/2*k^4+1/2*k^2-1)*JacobiSN(u,k)^2-1/2*JacobiCN(u,k)*JacobiDN(u,k)*u*(k-1)*(k+1)*(k^2-2)*JacobiSN(u,k)+1/2*k^4-k^2+1/2)*int(JacobiCN(u,k)^3*JacobiSN(u,k)*u*
JacobiDN(u,k),u)+1/6*(k^2-2)*(k+1)^3*(k-1)^3*((-1/2*k^4+1/2*k^2)*EllipticK(k)^2-EllipticE(k)*EllipticK(k)+EllipticE(k)^2)*u+1/3*(k^4-k^2+1)*(k^2-2)*k^2*(k+1)*(k-1)*((-1/2*k^4+1/2*k^2)*EllipticK(k)^2-EllipticE(k)
*EllipticK(k)+EllipticE(k)^2)*u*JacobiSN(u,k)^4+4/3*(k^4-k^2+1)*EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^4*JacobiCN(u,k)*JacobiDN(u,k)*int(EllipticE(JacobiSN(u,k)
,k)*JacobiSN(u,k)^4,u)+8/3*EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^2*JacobiCN(u,k)*(-1+(yt+1/2)*k^6+(-yt-5/4)*k^4+(yt+7/4)*k^2)*JacobiDN(u,k)*int(JacobiCN(u,k)*
EllipticE(JacobiSN(u,k),k)*JacobiSN(u,k)*JacobiDN(u,k)*u,u)+4/3*(k^4-k^2+1)*EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^6*JacobiCN(u,k)*JacobiDN(u,k)*int(JacobiCN(u,
k)^2*JacobiSN(u,k)^4*u,u)+4/3*(k^4-k^2+1)*EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^2*JacobiCN(u,k)*JacobiDN(u,k)*int(JacobiCN(u,k)*EllipticE(JacobiSN(u,k),k)^2*
JacobiSN(u,k)*JacobiDN(u,k),u)+4/3*(k^4-k^2+1)*EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^4*JacobiCN(u,k)*JacobiDN(u,k)*int(JacobiCN(u,k)^3*EllipticE(JacobiSN(u,k),
k)*JacobiSN(u,k)*JacobiDN(u,k)*u,u)+5*(k^4-k^2+1)*JacobiSN(u,k)*k^4*JacobiCN(u,k)*((-1/2*k^4+1/2*k^2)*EllipticK(k)^2-EllipticE(k)*EllipticK(k)+EllipticE(k)^2)*JacobiDN(u,k)*int(JacobiCN(u,k)^2*EllipticE(JacobiSN
(u,k),k)*JacobiSN(u,k)^2*JacobiDN(u,k)^2,u)-2/9*(1-JacobiSN(u,k)^2)^(1/2)*EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^2*(JacobiCN(u,k)*JacobiDN(u,k)*JacobiSN(u,k)*(k
^4-k^2+1)*EllipticE(JacobiSN(u,k),k)+(k^6-k^4+k^2)*JacobiSN(u,k)^4+(-k^6+1/2*k^4+1/2*k^2-1)*JacobiSN(u,k)^2-1/2*JacobiCN(u,k)*JacobiDN(u,k)*u*(k-1)*(k+1)*(k^2-2)*JacobiSN(u,k)+1/2*k^4-k^2+1/2)*(1-JacobiSN(u,k)^2
*k^2)^(1/2)-1/2*(k^2-2)*(k+1)*(k-1)*((-1/2*k^4+1/2*k^2)*EllipticK(k)^2-EllipticE(k)*EllipticK(k)+EllipticE(k)^2)*u*(JacobiDN(u,k)^2*k^4*JacobiCN(u,k)^4-2/3*(k^2-1/2)*k^2*JacobiDN(u,k)^2*JacobiCN(u,k)^2+2/3*k^6-1
/3*k^4-1/3*k^2+2/3)*JacobiSN(u,k)^2)*(JacobiSN(u,k)-1)*(k*JacobiSN(u,k)+1)*B*(JacobiSN(u,k)+1)*Gtilde*H(tau1)^2/(k^2-1)^2/C^2/k^6/(-k^4*EllipticK(k)^2+k^2*EllipticK(k)^2+2*EllipticE(k)^2-2*EllipticE(k)*EllipticK
(k))/(k^2*JacobiSN(u,k)^4-JacobiSN(u,k)^2*k^2-JacobiSN(u,k)^2+1)
:

IntA := int(JacobiCN(u,k)*JacobiSN(u,k)*JacobiDN(u,k)*u,u):
IntB := int(JacobiCN(u,k)^2*JacobiSN(u,k)^2*JacobiDN(u,k)^2*EllipticE(JacobiSN(u,k),k),u):
IntC := int(JacobiCN(u,k)^2*JacobiSN(u,k)^2*JacobiDN(u,k)^2*u,u):
IntD := int(JacobiCN(u,k)^2*JacobiSN(u,k)^2*u,u):
IntE := int(JacobiCN(u,k)^2*u,u):
IntF := int(EllipticE(JacobiSN(u,k),k),u):
IntG := int(JacobiSN(u,k)^4*u,u):
IntH := int(JacobiSN(u,k)^2*EllipticE(JacobiSN(u,k),k),u):
IntI := int(JacobiCN(u,k)*JacobiSN(u,k)*JacobiDN(u,k)*u^2,u):
IntK := int(JacobiSN(u,k)^2*u,u):
IntL := int(JacobiCN(u,k)^3*JacobiSN(u,k)*JacobiDN(u,k)*u^2,u):
IntM := int(JacobiCN(u,k)^3*JacobiSN(u,k)*u*JacobiDN(u,k),u):
IntN := int(EllipticE(JacobiSN(u,k),k)*JacobiSN(u,k)^4,u):
IntO := int(JacobiCN(u,k)*EllipticE(JacobiSN(u,k),k)*JacobiSN(u,k)*JacobiDN(u,k)*u,u):
IntP := int(JacobiCN(u,k)^2*JacobiSN(u,k)^4*u,u):
IntQ := int(JacobiCN(u,k)*EllipticE(JacobiSN(u,k),k)^2*JacobiSN(u,k)*JacobiDN(u,k),u):
IntR := int(JacobiCN(u,k)^3*EllipticE(JacobiSN(u,k),k)*JacobiSN(u,k)*JacobiDN(u,k)*u,u):

simp :=
-(JacobiSN(u,k)+1)*(JacobiSN(u,k)-1)*(k*JacobiSN(u,k)-1)*JacobiSN(u,k)*(-1/3*JacobiSN(u,k)*(1-JacobiSN(u,k)^2)^(1/2)*k^2*JacobiCN(u,k)*JacobiDN(u,k)*(k^4-k^2+1)*(1-JacobiSN(u,k)^2*k^2)^(1/2)+k^2*JacobiCN(u,k)*
JacobiDN(u,k)*(k-1)*(k+1)*(k^2-2)*IntA-1/3*JacobiCN(u,k)*JacobiDN(u,k)*(k-1)*(k+1)*(k^4-k^2+1)*EllipticF(JacobiSN(u,k),k)+2*JacobiDN(u,k)*(k^2-1/2)*JacobiCN(u,k)*
EllipticE(JacobiSN(u,k),k)-2/3*JacobiSN(u,k)*k^2*JacobiDN(u,k)^2*(k^4-k^2+1)*JacobiCN(u,k)^2-1/2*(k+1)*JacobiDN(u,k)*u*(k-1)*((k^4-2*k^2)*JacobiSN(u,k)^2-2/3*k^4-4/3*k^2+4/3)*JacobiCN(u,k)+((k^6-k^4+k^2)*
JacobiSN(u,k)^4+(-k^6+1/2*k^4+1/2*k^2-1)*JacobiSN(u,k)^2+1/2*k^4-k^2+1/2)*JacobiSN(u,k)*k^2)*Delta(tau1)^2*((k^4-k^2)*EllipticK(k)^2+2*EllipticE(k)*EllipticK(k)-2*EllipticE(k)^2)*(k*JacobiSN(u,k)+1)/k^2/(k^2-1)^
2/(k^4*EllipticK(k)^2-k^2*EllipticK(k)^2-2*EllipticE(k)^2+2*EllipticE(k)*EllipticK(k))/(k^2*JacobiSN(u,k)^4-JacobiSN(u,k)^2*k^2-JacobiSN(u,k)^2+1)*C1-2/15*(k*JacobiSN(u,k)-1)*Delta(tau1)^3*(-4/3*(k^4-3/2*k^2+1)*
EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^4*(k^2+1)*JacobiCN(u,k)*JacobiDN(u,k)*IntD+2/3*EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+
3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^4*(k+1)^2*(k-1)^2*JacobiCN(u,k)*JacobiDN(u,k)*IntE+2/3*EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+
1))*k^2*(k+1)^2*(k-1)^2*JacobiCN(u,k)*JacobiDN(u,k)*IntF+8/3*(k^4-k^2+1)*(-1/2+(yt+1/2)*k^2)*EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k
^4*JacobiCN(u,k)*JacobiDN(u,k)*IntG-4/3*(k^4-3/2*k^2+1)*EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^2*(k^2+1)*JacobiCN(u,k)*JacobiDN(u,k)*IntH
-5/2*JacobiSN(u,k)*(k^2-2)*k^4*(k+1)*(k-1)*JacobiCN(u,k)*((-1/2*k^4+1/2*k^2)*EllipticK(k)^2-EllipticE(k)*EllipticK(k)+EllipticE(k)^2)*JacobiDN(u,k)*IntC
+1/2*(k+1)^2*(k-1)^2*JacobiCN(u,k)*(k^4*((-1/2*k^4+1/2*k^2)*EllipticK(k)^2-EllipticE(k)*EllipticK(k)+EllipticE(k)^2)*JacobiCN(u,k)^2-2/3*k^4*(k+1)*((-1/2+(yt+1/4)*u^2)*k^2+1
/4+(-2*yt-1/2)*u^2)*(k-1)*EllipticK(k)^2+4/3*(u^2*(yt+1/2)*k^8-u^2*(yt+1)*k^6+(1/2+(yt+5/4)*u^2)*k^4+(-3/2*u^2-1/4)*k^2+u^2)*EllipticE(k)*EllipticK(k)-1/3*EllipticE(k)^2*((u^2+2)*k^4+(-4*u^2-1)*k^2+4*u^2))*
JacobiDN(u,k)*JacobiSN(u,k)+k^4*((k^6-k^4+k^2)*JacobiCN(u,k)^2-3/8*k^2-11/12-23/12*k^6+13/8*k^4)*JacobiCN(u,k)*((-1/2*k^4+1/2*k^2)*EllipticK(k)^2-EllipticE(k)*EllipticK(k)+EllipticE(k)^2)*JacobiDN(u,k)*JacobiSN(
u,k)^5-k^2*JacobiCN(u,k)*((-1/2*k^4+1/2*k^2)*EllipticK(k)^2-EllipticE(k)*EllipticK(k)+EllipticE(k)^2)*JacobiDN(u,k)*((k^8-1/2*k^6-1/2*k^4+k^2)*JacobiCN(u,k)^2-2/3*k^8-7/12*k^6+8/3*k^4-25/12*k^2+1/3)*JacobiSN(u,k
)^3+5/6*(k^4-k^2+1)*k^6*JacobiCN(u,k)*((-1/2*k^4+1/2*k^2)*EllipticK(k)^2-EllipticE(k)*EllipticK(k)+EllipticE(k)^2)*JacobiDN(u,k)*JacobiSN(u,k)^7+1/9*EllipticK(k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(
k^4-k^2+1))*(k+1)*(k-1)*((-2*k^6+2*k^4-2*k^2)*JacobiSN(u,k)^4+(2*k^6-k^4-k^2+2)*JacobiSN(u,k)^2+JacobiCN(u,k)*JacobiDN(u,k)*u*(k-1)*(k+1)*(k^2-2)*JacobiSN(u,k)-k^4+2*k^2-1)*EllipticF(JacobiSN(u,k),k)-2/3*(((-1/2
*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*EllipticK(k)*k^2*JacobiSN(u,k)^2+(-1/2*k^8+4/3*k^6-13/6*k^4+5/3*k^2-1/3)*EllipticK(k)^2+EllipticE(k)*(-2/3*k^6-2/3)*EllipticK(k)+EllipticE(k)^2*(k^4-k^2+1))
*(k^4-k^2+1)*JacobiSN(u,k)*JacobiCN(u,k)*JacobiDN(u,k)*EllipticE(JacobiSN(u,k),k)^2-8/3*(-1/2+(yt+1/2)*k^2)*EllipticK(k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^2*(JacobiCN(u,k)*JacobiDN(u
,k)*JacobiSN(u,k)*(k^4-k^2+1)*EllipticE(JacobiSN(u,k),k)+(k^6-k^4+k^2)*JacobiSN(u,k)^4+(-k^6+1/2*k^4+1/2*k^2-1)*JacobiSN(u,k)^2-1/2*JacobiCN(u,k)*JacobiDN(u,k)*u*(k-1)*(k+1)*(k^2-2)*JacobiSN(u,k)+1/2*k^4-k^2+1/2
)*IntA+(-2/9*(k^4-k^2+1)*EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*(k+1)*(k-1)*JacobiCN(u,k)*JacobiDN(u,k)*EllipticF(
JacobiSN(u,k),k)-2/3*(k^4-k^2+1)*EllipticK(k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^4*JacobiSN(u,k)^6-2/3*((-1/2*k^12+7/3*k^10-23/4*k^8+20/3*k^6-41/12*k^4+2/3)*EllipticK(k)^2-5/3*
EllipticE(k)*(k^4-13/10*k^2+1)*(k^2+1)*(k^4-k^2+1)*EllipticK(k)+EllipticE(k)^2*(k^4-k^2+1)^2)*k^2*JacobiSN(u,k)^4+1/3*EllipticK(k)*(k^2-2)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^2*(k+1)*(
k-1)*JacobiCN(u,k)*JacobiDN(u,k)*u*JacobiSN(u,k)^3+(((-1/2*k^4+1/2*k^2)*EllipticK(k)^2-EllipticE(k)*EllipticK(k)+EllipticE(k)^2)*(k^4-k^2+1)*JacobiDN(u,k)^2*k^4*JacobiCN(u,k)^4-2/3*((-1/2*k^4+1/2*k^2)*EllipticK(
k)^2-EllipticE(k)*EllipticK(k)+EllipticE(k)^2)*(k^4-k^2+1)*JacobiDN(u,k)^2*k^2*(k^2-1/2)*JacobiCN(u,k)^2+(7/3*k^6+2/9*k^8-55/18*k^4-2/9-1/3*k^14+14/9*k^2+19/18*k^12-14/9*k^10)*EllipticK(k)^2-4/9*(k^8+5/4*k^6-5/2
*k^4+5/4*k^2+1)*EllipticE(k)*(k^4-k^2+1)*EllipticK(k)+2/3*EllipticE(k)^2*(k^4-3/2*k^2+1)*(k^2+1)*(k^4-k^2+1))*JacobiSN(u,k)^2+2/3*(k^2-2)*((-1/2*k^8+7/6*k^6-19/12*k^4+13/12*k^2-1/6)*EllipticK(k)^2-1/3*(k^4-k^2+1
)*(k^2+5/2)*EllipticE(k)*EllipticK(k)+EllipticE(k)^2*(k^4-k^2+1))*(k+1)*(k-1)*JacobiCN(u,k)*JacobiDN(u,k)*u*JacobiSN(u,k)-1/3*((-1/2*k^8+4/3*k^6-13/6*k^4+5/3*k^2-1/3)*EllipticK(k)^2+EllipticE(k)*(-2/3*k^6-2/3)*
EllipticK(k)+EllipticE(k)^2*(k^4-k^2+1))*(k+1)^2*(k-1)^2)*EllipticE(JacobiSN(u,k),k)-4/3*(-1/2+(yt+1/2)*k^2)*EllipticK(k)*JacobiSN(u,k)*(k^2-2)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^2*(k
+1)*(k-1)*JacobiCN(u,k)*JacobiDN(u,k)*IntI-8/3*(k^4-3/2*k^2+1)*(-1/2+(yt+1/2)*k^2)*EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-
k^2+1))*k^2*(k^2+1)*JacobiCN(u,k)*JacobiDN(u,k)*IntK-2/3*EllipticK(k)*JacobiSN(u,k)*(k^2-2)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^4*(k+1)*(k-1)*JacobiCN(u,k)*JacobiDN
(u,k)*IntL-4/3*EllipticK(k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^4*(JacobiCN(u,k)*JacobiDN(u,k)*JacobiSN(u,k)*(k^4-k^2+1)*EllipticE(
JacobiSN(u,k),k)+(k^6-k^4+k^2)*JacobiSN(u,k)^4+(-k^6+1/2*k^4+1/2*k^2-1)*JacobiSN(u,k)^2-1/2*JacobiCN(u,k)*JacobiDN(u,k)*u*(k-1)*(k+1)*(k^2-2)*JacobiSN(u,k)+1/2*k^4-k^2+1/2)*IntM
+1/6*(k^2-2)*(k+1)^3*(k-1)^3*((-1/2*k^4+1/2*k^2)*EllipticK(k)^2-EllipticE(k)*EllipticK(k)+EllipticE(k)^2)*u+1/3*(k^4-k^2+1)*(k^2-2)*k^2*(k+1)*(k-1)*((-1/2*k^4+1/2*k^2)*EllipticK(k)^2-EllipticE(k)
*EllipticK(k)+EllipticE(k)^2)*u*JacobiSN(u,k)^4+4/3*(k^4-k^2+1)*EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^4*JacobiCN(u,k)*JacobiDN(u,k)*IntN+8/3*EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^2*JacobiCN(u,k)*(-1+(yt+1/2)*k^6+(-yt-5/4)*k^4+(yt+7/4)*k^2)*JacobiDN(u,k)*IntO+4/3*(k^4-k^2+1)*EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^6*JacobiCN(u,k)*JacobiDN(u,k)*IntP+4/3*(k^4-k^2+1)*EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^2*JacobiCN(u,k)*JacobiDN(u,k)*IntQ+4/3*(k^4-k^2+1)*EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^4*JacobiCN(u,k)*JacobiDN(u,k)*IntR+5*(k^4-k^2+1)*JacobiSN(u,k)*k^4*JacobiCN(u,k)*((-1/2*k^4+1/2*k^2)*EllipticK(k)^2-EllipticE(k)*EllipticK(k)+EllipticE(k)^2)*JacobiDN(u,k)*IntB-2/9*(1-JacobiSN(u,k)^2)^(1/2)*EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^2*(JacobiCN(u,k)*JacobiDN(u,k)*JacobiSN(u,k)*(k
^4-k^2+1)*EllipticE(JacobiSN(u,k),k)+(k^6-k^4+k^2)*JacobiSN(u,k)^4+(-k^6+1/2*k^4+1/2*k^2-1)*JacobiSN(u,k)^2-1/2*JacobiCN(u,k)*JacobiDN(u,k)*u*(k-1)*(k+1)*(k^2-2)*JacobiSN(u,k)+1/2*k^4-k^2+1/2)*(1-JacobiSN(u,k)^2
*k^2)^(1/2)-1/2*(k^2-2)*(k+1)*(k-1)*((-1/2*k^4+1/2*k^2)*EllipticK(k)^2-EllipticE(k)*EllipticK(k)+EllipticE(k)^2)*u*(JacobiDN(u,k)^2*k^4*JacobiCN(u,k)^4-2/3*(k^2-1/2)*k^2*JacobiDN(u,k)^2*JacobiCN(u,k)^2+2/3*k^6-1
/3*k^4-1/3*k^2+2/3)*JacobiSN(u,k)^2)*(JacobiSN(u,k)-1)*(k*JacobiSN(u,k)+1)*B*(JacobiSN(u,k)+1)*Gtilde*H(tau1)^2/(k^2-1)^2/C^2/k^6/(-k^4*EllipticK(k)^2+k^2*EllipticK(k)^2+2*EllipticE(k)^2-2*EllipticE(k)*EllipticK
(k))/(k^2*JacobiSN(u,k)^4-JacobiSN(u,k)^2*k^2-JacobiSN(u,k)^2+1)
:

y1inhom - simp:
#print(%):
#quit:


IntBad := int(EllipticE(JacobiSN(u,k),k),u):

IntAEval := 1/2*JacobiSN(u,k)^2*u-1/2*(u-EllipticE(JacobiSN(u,k),k))/k^2:
IntBEval :=
1/60*((-4*k^4+12*k^2-8)*IntBad+(4*k^4-4*k^2+4)*EllipticE(JacobiSN(u,k),k)^2-12*JacobiDN(u,k)*(k^2*JacobiCN(u,k)^2-2/3*k^2+1/3)*JacobiSN(u,k)*JacobiCN(u,k)*k^2*EllipticE(JacobiSN(u,k),k
)+2*JacobiSN(u,k)^6*k^6+(-3*k^6-3*k^4)*JacobiSN(u,k)^4+6*JacobiSN(u,k)^2*k^4+JacobiDN(u,k)^4*(2*k^2-1))/k^4:
IntCEval :=
1/60*((-8*k^4+8*k^2-8)*IntBad+8*u*(k^4-k^2+1)*EllipticE(JacobiSN(u,k),k)+(-4*k^4+2*k^2)*JacobiSN(u,k)^2-12*JacobiCN(u,k)*JacobiDN(u,k)*k^2*(k^2*JacobiCN(u,k)^2-2/3*k^2+1/3)*u*JacobiSN(
u,k)-3*JacobiCN(u,k)^4*k^4-2*u^2*k^4+6*u^2*k^2-4*u^2)/k^4:
IntDEval := 1/6*(-2*JacobiDN(u,k)*u*k^2*JacobiCN(u,k)*JacobiSN(u,k)-2*EllipticE(JacobiSN(u,k),k)*k^2*u+JacobiSN(u,k)^2*k^2+2*u^2*k^2+2*IntBad*k^2+4*EllipticE(JacobiSN(u,k),k)*u-2*u^2-4*IntBad)/k^4:
IntEEval := 1/2*(-2*IntBad+2*EllipticE(JacobiSN(u,k),k)*u+u^2*(k^2-1))/k^2:
IntFEval := IntBad:
IntGEval := 1/6*((4*k^2+4)*IntBad+(-4*k^2*u-4*u)*EllipticE(JacobiSN(u,k),k)-JacobiSN(u,k)^2*k^2+2*JacobiDN(u,k)*u*k^2*JacobiCN(u,k)*JacobiSN(u,k)+u^2*(k^2+2))/k^4:
IntHEval := 1/2*(-EllipticE(JacobiSN(u,k),k)^2+2*IntBad)/k^2:
IntIEval := 1/2*(JacobiSN(u,k)^2*u^2*k^2+2*EllipticE(JacobiSN(u,k),k)*u-u^2-2*IntBad)/k^2:
IntKEval := 1/2*(-2*EllipticE(JacobiSN(u,k),k)*u+u^2+2*IntBad)/k^2:
IntLEval := 1/12*(-3*JacobiCN(u,k)^4*u^2*k^4+2*JacobiDN(u,k)*u*k^2*JacobiCN(u,k)*JacobiSN(u,k)+3*u^2*k^4+8*EllipticE(JacobiSN(u,k),k)*k^2*u-JacobiSN(u,k)^2*k^2-5*u^2*k^2-8*IntBad*k^2-4*EllipticE(
JacobiSN(u,k),k)*u+2*u^2+4*IntBad)/k^4:
IntMEval := 1/12*((4*k^2-2)*EllipticE(JacobiSN(u,k),k)-3*JacobiCN(u,k)^4*u*k^4+3*k^4*u+JacobiCN(u,k)*JacobiDN(u,k)*JacobiSN(u,k)*k^2-5*k^2*u+2*u)/k^4:
IntNEval := 1/12*((4*k^2+8)*IntBad+(-4*k^2-4)*EllipticE(JacobiSN(u,k),k)^2+4*JacobiDN(u,k)*EllipticE(JacobiSN(u,k),k)*k^2*JacobiCN(u,k)*JacobiSN(u,k)+JacobiDN(u,k)^4)/k^4:
IntOEval := 1/12*((4*k^2-8)*IntBad+3*EllipticE(JacobiSN(u,k),k)^2+(6*JacobiSN(u,k)^2*u*k^2-4*k^2*u+2*u)*EllipticE(JacobiSN(u,k),k)+2*JacobiDN(u,k)*u*k^2*JacobiCN(u,k)*JacobiSN(u,k)+u^2*k^2-
JacobiSN(u,k)^2*k^2-u^2)/k^2:
IntPEval := 1/60*((8*k^4+12*k^2-32)*IntBad-8*(k^4+3/2*k^2-4)*u*EllipticE(JacobiSN(u,k),k)+(4*k^4+8*k^2)*JacobiSN(u,k)^2+12*k^2*JacobiCN(u,k)*(k^2*JacobiCN(u,k)^2-2/3*k^2-4/3)*JacobiDN(u,k)*u*
JacobiSN(u,k)+3*JacobiCN(u,k)^4*k^4+2*u^2*k^4+14*u^2*k^2-16*u^2)/k^6:
IntQEval := 1/12*((4*k^2-4)*IntBad+(6*JacobiSN(u,k)^2*k^2-4*k^2+2)*EllipticE(JacobiSN(u,k),k)^2+4*JacobiDN(u,k)*EllipticE(JacobiSN(u,k),k)*k^2*JacobiCN(u,k)*JacobiSN(u,k)+JacobiDN(u,k)^4)/k^2:
IntREval := 1/240*((48*k^4-128*k^2+48)*IntBad+(40*k^2-20)*EllipticE(JacobiSN(u,k),k)^2+(-60*JacobiCN(u,k)^4*u*k^4+12*k^4*u+20*JacobiCN(u,k)*JacobiDN(u,k)*JacobiSN(u,k)*k^2+28*k^2*u-8*u)*EllipticE(
JacobiSN(u,k),k)+3*JacobiCN(u,k)^4*k^4+12*JacobiCN(u,k)^3*JacobiSN(u,k)*JacobiDN(u,k)*k^4*u+12*(k^2+1/3)*k^2*JacobiDN(u,k)*JacobiSN(u,k)*u*JacobiCN(u,k)+(-6*k^4-2*k^2)*JacobiSN(u,k)^2+12*u^2*k^4-16*u^2*k^2+5*
JacobiDN(u,k)^4+4*u^2)/k^4:



IntA:
IntegrationTools:-Parts(%, u):
simplify(%, size):

% - IntAEval:

expand(%):

#print(%):
#quit:

IntB:
IntegrationTools:-Parts(%, EllipticE(JacobiSN(u,k),k)):
IntegrationTools:-Expand(%):
IntegrationTools:-Parts(%, u):
simplify(%, size):

% - IntBEval:

#print(%):
#quit:


IntC:
IntegrationTools:-Parts(%, u):
IntegrationTools:-Expand(%):
simplify(%, size):

% - IntCEval:

#print(%):
#quit:

IntD:
IntegrationTools:-Parts(%, u):
IntegrationTools:-Expand(%):
simplify(%, size):

% - IntDEval:

#print(%):
#quit:

IntE:
IntegrationTools:-Parts(%, u):
IntegrationTools:-Expand(%):
simplify(%, size):

% - IntEEval:

#print(%):
#quit:

IntF:

% - IntFEval:

#print(%):
#quit:

IntG:
IntegrationTools:-Parts(%, u):
IntegrationTools:-Expand(%):
simplify(%, size):

% - IntGEval:

#print(%):
#quit:

IntH:
IntegrationTools:-Parts(%, EllipticE(JacobiSN(u,k),k)):
IntegrationTools:-Expand(%):
IntegrationTools:-Parts(%, u):
simplify(%, size):

% - IntHEval:

#print(%):
#quit:

IntI:
IntegrationTools:-Parts(%, u^2):
IntegrationTools:-Expand(%):
IntegrationTools:-Parts(%, u):
IntegrationTools:-Expand(%):
simplify(%, size):

% - IntIEval:

#print(%):
#quit:

IntK:
IntegrationTools:-Parts(%, u):
IntegrationTools:-Expand(%):
simplify(%, size):

% - IntKEval:

#print(%):
#quit:

IntL:
IntegrationTools:-Parts(%, u^2):
IntegrationTools:-Expand(%):
IntegrationTools:-Parts(%, u):
IntegrationTools:-Expand(%):
simplify(%, size):

% - IntLEval:

#print(%):
#quit:

IntM:
IntegrationTools:-Parts(%, u):
IntegrationTools:-Expand(%):
simplify(%, size):

% - IntMEval:

#print(%):
#quit:

IntN:
IntegrationTools:-Parts(%, EllipticE(JacobiSN(u,k),k)):
IntegrationTools:-Expand(%):
IntegrationTools:-Parts(%, u):
IntegrationTools:-Expand(%):
simplify(%, size):

% - IntNEval:

#print(%):
#quit:

IntO:
IntegrationTools:-Parts(%, EllipticE(JacobiSN(u,k),k)*u):
IntegrationTools:-Expand(%):
[op(1..,%)]:
[%[1], IntegrationTools:-Parts(%[2], u),
       IntegrationTools:-Parts(%[3], EllipticE(JacobiSN(u,k),k))]:
IntegrationTools:-Expand(%):
[%[1], %[2], IntegrationTools:-Parts(%[3], u)]:
`+`(op(%)):
IntegrationTools:-Expand(%):

simplify(%, size):

% - IntOEval:

#print(%):
#quit:

IntP:
IntegrationTools:-Parts(%, u):
IntegrationTools:-Expand(%):
simplify(%, size):

% - IntPEval:

#print(%):
#quit:

IntQ:
IntegrationTools:-Parts(%, EllipticE(JacobiSN(u,k),k)^2):
IntegrationTools:-Expand(%):
IntegrationTools:-Parts(%, EllipticE(JacobiSN(u,k),k)):
IntegrationTools:-Expand(%):
IntegrationTools:-Parts(%, u):
IntegrationTools:-Expand(%):
simplify(%, size):

% - IntQEval:

#print(%):
#quit:

IntR:
IntegrationTools:-Parts(%, EllipticE(JacobiSN(u,k),k)*u):
IntegrationTools:-Expand(%):
[op(1..,%)]:
[%[1], IntegrationTools:-Parts(%[2], u),
       IntegrationTools:-Parts(%[3], EllipticE(JacobiSN(u,k),k))]:
IntegrationTools:-Expand(%):
[%[1], %[2], IntegrationTools:-Parts(%[3], u)]:
`+`(op(%)):
IntegrationTools:-Expand(%):
simplify(%, size):

% - IntREval:

#print(%):
#quit:



IntA := IntAEval:
IntB := IntBEval:
IntC := IntCEval:
IntD := IntDEval:
IntE := IntEEval:
IntF := IntFEval:
IntG := IntGEval:
IntH := IntHEval:
IntI := IntIEval:
IntJ := IntJEval:
IntK := IntKEval:
IntL := IntLEval:
IntM := IntMEval:
IntN := IntNEval:
IntO := IntOEval:
IntP := IntPEval:
IntQ := IntQEval:
IntR := IntREval:

simp__cleaner :=
-(JacobiSN(u,k)+1)*(JacobiSN(u,k)-1)*(k*JacobiSN(u,k)-1)*JacobiSN(u,k)*(-1/3*JacobiSN(u,k)*(1-JacobiSN(u,k)^2)^(1/2)*k^2*JacobiCN(u,k)*JacobiDN(u,k)*(k^4-k^2+1)*(1-JacobiSN(u,k)^2*k^2)^(1/2)+k^2*JacobiCN(u,k)*
JacobiDN(u,k)*(k-1)*(k+1)*(k^2-2)*IntA-1/3*JacobiCN(u,k)*JacobiDN(u,k)*(k-1)*(k+1)*(k^4-k^2+1)*EllipticF(JacobiSN(u,k),k)+2*JacobiDN(u,k)*(k^2-1/2)*JacobiCN(u,k)*
EllipticE(JacobiSN(u,k),k)-2/3*JacobiSN(u,k)*k^2*JacobiDN(u,k)^2*(k^4-k^2+1)*JacobiCN(u,k)^2-1/2*(k+1)*JacobiDN(u,k)*u*(k-1)*((k^4-2*k^2)*JacobiSN(u,k)^2-2/3*k^4-4/3*k^2+4/3)*JacobiCN(u,k)+((k^6-k^4+k^2)*
JacobiSN(u,k)^4+(-k^6+1/2*k^4+1/2*k^2-1)*JacobiSN(u,k)^2+1/2*k^4-k^2+1/2)*JacobiSN(u,k)*k^2)*Delta(tau1)^2*((k^4-k^2)*EllipticK(k)^2+2*EllipticE(k)*EllipticK(k)-2*EllipticE(k)^2)*(k*JacobiSN(u,k)+1)/k^2/(k^2-1)^
2/(k^4*EllipticK(k)^2-k^2*EllipticK(k)^2-2*EllipticE(k)^2+2*EllipticE(k)*EllipticK(k))/(k^2*JacobiSN(u,k)^4-JacobiSN(u,k)^2*k^2-JacobiSN(u,k)^2+1)*C1-2/15*(k*JacobiSN(u,k)-1)*Delta(tau1)^3*(-4/3*(k^4-3/2*k^2+1)*
EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^4*(k^2+1)*JacobiCN(u,k)*JacobiDN(u,k)*IntD+2/3*EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+
3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^4*(k+1)^2*(k-1)^2*JacobiCN(u,k)*JacobiDN(u,k)*IntE+2/3*EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+
1))*k^2*(k+1)^2*(k-1)^2*JacobiCN(u,k)*JacobiDN(u,k)*IntF+8/3*(k^4-k^2+1)*(-1/2+(yt+1/2)*k^2)*EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k
^4*JacobiCN(u,k)*JacobiDN(u,k)*IntG-4/3*(k^4-3/2*k^2+1)*EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^2*(k^2+1)*JacobiCN(u,k)*JacobiDN(u,k)*IntH
-5/2*JacobiSN(u,k)*(k^2-2)*k^4*(k+1)*(k-1)*JacobiCN(u,k)*((-1/2*k^4+1/2*k^2)*EllipticK(k)^2-EllipticE(k)*EllipticK(k)+EllipticE(k)^2)*JacobiDN(u,k)*IntC
+1/2*(k+1)^2*(k-1)^2*JacobiCN(u,k)*(k^4*((-1/2*k^4+1/2*k^2)*EllipticK(k)^2-EllipticE(k)*EllipticK(k)+EllipticE(k)^2)*JacobiCN(u,k)^2-2/3*k^4*(k+1)*((-1/2+(yt+1/4)*u^2)*k^2+1
/4+(-2*yt-1/2)*u^2)*(k-1)*EllipticK(k)^2+4/3*(u^2*(yt+1/2)*k^8-u^2*(yt+1)*k^6+(1/2+(yt+5/4)*u^2)*k^4+(-3/2*u^2-1/4)*k^2+u^2)*EllipticE(k)*EllipticK(k)-1/3*EllipticE(k)^2*((u^2+2)*k^4+(-4*u^2-1)*k^2+4*u^2))*
JacobiDN(u,k)*JacobiSN(u,k)+k^4*((k^6-k^4+k^2)*JacobiCN(u,k)^2-3/8*k^2-11/12-23/12*k^6+13/8*k^4)*JacobiCN(u,k)*((-1/2*k^4+1/2*k^2)*EllipticK(k)^2-EllipticE(k)*EllipticK(k)+EllipticE(k)^2)*JacobiDN(u,k)*JacobiSN(
u,k)^5-k^2*JacobiCN(u,k)*((-1/2*k^4+1/2*k^2)*EllipticK(k)^2-EllipticE(k)*EllipticK(k)+EllipticE(k)^2)*JacobiDN(u,k)*((k^8-1/2*k^6-1/2*k^4+k^2)*JacobiCN(u,k)^2-2/3*k^8-7/12*k^6+8/3*k^4-25/12*k^2+1/3)*JacobiSN(u,k
)^3+5/6*(k^4-k^2+1)*k^6*JacobiCN(u,k)*((-1/2*k^4+1/2*k^2)*EllipticK(k)^2-EllipticE(k)*EllipticK(k)+EllipticE(k)^2)*JacobiDN(u,k)*JacobiSN(u,k)^7+1/9*EllipticK(k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(
k^4-k^2+1))*(k+1)*(k-1)*((-2*k^6+2*k^4-2*k^2)*JacobiSN(u,k)^4+(2*k^6-k^4-k^2+2)*JacobiSN(u,k)^2+JacobiCN(u,k)*JacobiDN(u,k)*u*(k-1)*(k+1)*(k^2-2)*JacobiSN(u,k)-k^4+2*k^2-1)*EllipticF(JacobiSN(u,k),k)-2/3*(((-1/2
*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*EllipticK(k)*k^2*JacobiSN(u,k)^2+(-1/2*k^8+4/3*k^6-13/6*k^4+5/3*k^2-1/3)*EllipticK(k)^2+EllipticE(k)*(-2/3*k^6-2/3)*EllipticK(k)+EllipticE(k)^2*(k^4-k^2+1))
*(k^4-k^2+1)*JacobiSN(u,k)*JacobiCN(u,k)*JacobiDN(u,k)*EllipticE(JacobiSN(u,k),k)^2-8/3*(-1/2+(yt+1/2)*k^2)*EllipticK(k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^2*(JacobiCN(u,k)*JacobiDN(u
,k)*JacobiSN(u,k)*(k^4-k^2+1)*EllipticE(JacobiSN(u,k),k)+(k^6-k^4+k^2)*JacobiSN(u,k)^4+(-k^6+1/2*k^4+1/2*k^2-1)*JacobiSN(u,k)^2-1/2*JacobiCN(u,k)*JacobiDN(u,k)*u*(k-1)*(k+1)*(k^2-2)*JacobiSN(u,k)+1/2*k^4-k^2+1/2
)*IntA+(-2/9*(k^4-k^2+1)*EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*(k+1)*(k-1)*JacobiCN(u,k)*JacobiDN(u,k)*EllipticF(
JacobiSN(u,k),k)-2/3*(k^4-k^2+1)*EllipticK(k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^4*JacobiSN(u,k)^6-2/3*((-1/2*k^12+7/3*k^10-23/4*k^8+20/3*k^6-41/12*k^4+2/3)*EllipticK(k)^2-5/3*
EllipticE(k)*(k^4-13/10*k^2+1)*(k^2+1)*(k^4-k^2+1)*EllipticK(k)+EllipticE(k)^2*(k^4-k^2+1)^2)*k^2*JacobiSN(u,k)^4+1/3*EllipticK(k)*(k^2-2)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^2*(k+1)*(
k-1)*JacobiCN(u,k)*JacobiDN(u,k)*u*JacobiSN(u,k)^3+(((-1/2*k^4+1/2*k^2)*EllipticK(k)^2-EllipticE(k)*EllipticK(k)+EllipticE(k)^2)*(k^4-k^2+1)*JacobiDN(u,k)^2*k^4*JacobiCN(u,k)^4-2/3*((-1/2*k^4+1/2*k^2)*EllipticK(
k)^2-EllipticE(k)*EllipticK(k)+EllipticE(k)^2)*(k^4-k^2+1)*JacobiDN(u,k)^2*k^2*(k^2-1/2)*JacobiCN(u,k)^2+(7/3*k^6+2/9*k^8-55/18*k^4-2/9-1/3*k^14+14/9*k^2+19/18*k^12-14/9*k^10)*EllipticK(k)^2-4/9*(k^8+5/4*k^6-5/2
*k^4+5/4*k^2+1)*EllipticE(k)*(k^4-k^2+1)*EllipticK(k)+2/3*EllipticE(k)^2*(k^4-3/2*k^2+1)*(k^2+1)*(k^4-k^2+1))*JacobiSN(u,k)^2+2/3*(k^2-2)*((-1/2*k^8+7/6*k^6-19/12*k^4+13/12*k^2-1/6)*EllipticK(k)^2-1/3*(k^4-k^2+1
)*(k^2+5/2)*EllipticE(k)*EllipticK(k)+EllipticE(k)^2*(k^4-k^2+1))*(k+1)*(k-1)*JacobiCN(u,k)*JacobiDN(u,k)*u*JacobiSN(u,k)-1/3*((-1/2*k^8+4/3*k^6-13/6*k^4+5/3*k^2-1/3)*EllipticK(k)^2+EllipticE(k)*(-2/3*k^6-2/3)*
EllipticK(k)+EllipticE(k)^2*(k^4-k^2+1))*(k+1)^2*(k-1)^2)*EllipticE(JacobiSN(u,k),k)-4/3*(-1/2+(yt+1/2)*k^2)*EllipticK(k)*JacobiSN(u,k)*(k^2-2)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^2*(k
+1)*(k-1)*JacobiCN(u,k)*JacobiDN(u,k)*IntI-8/3*(k^4-3/2*k^2+1)*(-1/2+(yt+1/2)*k^2)*EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-
k^2+1))*k^2*(k^2+1)*JacobiCN(u,k)*JacobiDN(u,k)*IntK-2/3*EllipticK(k)*JacobiSN(u,k)*(k^2-2)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^4*(k+1)*(k-1)*JacobiCN(u,k)*JacobiDN
(u,k)*IntL-4/3*EllipticK(k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^4*(JacobiCN(u,k)*JacobiDN(u,k)*JacobiSN(u,k)*(k^4-k^2+1)*EllipticE(
JacobiSN(u,k),k)+(k^6-k^4+k^2)*JacobiSN(u,k)^4+(-k^6+1/2*k^4+1/2*k^2-1)*JacobiSN(u,k)^2-1/2*JacobiCN(u,k)*JacobiDN(u,k)*u*(k-1)*(k+1)*(k^2-2)*JacobiSN(u,k)+1/2*k^4-k^2+1/2)*IntM
+1/6*(k^2-2)*(k+1)^3*(k-1)^3*((-1/2*k^4+1/2*k^2)*EllipticK(k)^2-EllipticE(k)*EllipticK(k)+EllipticE(k)^2)*u+1/3*(k^4-k^2+1)*(k^2-2)*k^2*(k+1)*(k-1)*((-1/2*k^4+1/2*k^2)*EllipticK(k)^2-EllipticE(k)
*EllipticK(k)+EllipticE(k)^2)*u*JacobiSN(u,k)^4+4/3*(k^4-k^2+1)*EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^4*JacobiCN(u,k)*JacobiDN(u,k)*IntN+8/3*EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^2*JacobiCN(u,k)*(-1+(yt+1/2)*k^6+(-yt-5/4)*k^4+(yt+7/4)*k^2)*JacobiDN(u,k)*IntO+4/3*(k^4-k^2+1)*EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^6*JacobiCN(u,k)*JacobiDN(u,k)*IntP+4/3*(k^4-k^2+1)*EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^2*JacobiCN(u,k)*JacobiDN(u,k)*IntQ+4/3*(k^4-k^2+1)*EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^4*JacobiCN(u,k)*JacobiDN(u,k)*IntR+5*(k^4-k^2+1)*JacobiSN(u,k)*k^4*JacobiCN(u,k)*((-1/2*k^4+1/2*k^2)*EllipticK(k)^2-EllipticE(k)*EllipticK(k)+EllipticE(k)^2)*JacobiDN(u,k)*IntB-2/9*(1-JacobiSN(u,k)^2)^(1/2)*EllipticK(k)*JacobiSN(u,k)*((-1/2*k^4+3/2*k^2-1)*EllipticK(k)+EllipticE(k)*(k^4-k^2+1))*k^2*(JacobiCN(u,k)*JacobiDN(u,k)*JacobiSN(u,k)*(k
^4-k^2+1)*EllipticE(JacobiSN(u,k),k)+(k^6-k^4+k^2)*JacobiSN(u,k)^4+(-k^6+1/2*k^4+1/2*k^2-1)*JacobiSN(u,k)^2-1/2*JacobiCN(u,k)*JacobiDN(u,k)*u*(k-1)*(k+1)*(k^2-2)*JacobiSN(u,k)+1/2*k^4-k^2+1/2)*(1-JacobiSN(u,k)^2
*k^2)^(1/2)-1/2*(k^2-2)*(k+1)*(k-1)*((-1/2*k^4+1/2*k^2)*EllipticK(k)^2-EllipticE(k)*EllipticK(k)+EllipticE(k)^2)*u*(JacobiDN(u,k)^2*k^4*JacobiCN(u,k)^4-2/3*(k^2-1/2)*k^2*JacobiDN(u,k)^2*JacobiCN(u,k)^2+2/3*k^6-1
/3*k^4-1/3*k^2+2/3)*JacobiSN(u,k)^2)*(JacobiSN(u,k)-1)*(k*JacobiSN(u,k)+1)*B*(JacobiSN(u,k)+1)*Gtilde*H(tau1)^2/(k^2-1)^2/C^2/k^6/(-k^4*EllipticK(k)^2+k^2*EllipticK(k)^2+2*EllipticE(k)^2-2*EllipticE(k)*EllipticK
(k))/(k^2*JacobiSN(u,k)^4-JacobiSN(u,k)^2*k^2-JacobiSN(u,k)^2+1)
:

# I forgot to apply this at the beginning the first time
eval(%, yt = 1/m*(1-m-E/K)):

expand(%):
collect(%, C1, x ->simplify(x)):
#lprint(%):
#quit:

simp__cleanest :=
-2/135*(-(JacobiCN(u,k)*JacobiDN(u,k)*JacobiSN(u,k)*(k^4-k^2+1)*EllipticE(JacobiSN(u,k),k)+(k^6-k^4+k^2)*JacobiSN(u,k)^4+(-k^6+1/2*k^4+1/2*k^2-1
)*JacobiSN(u,k)^2-1/2*JacobiCN(u,k)*JacobiDN(u,k)*u*(k-1)*(k+1)*(k^2-2)*JacobiSN(u,k)+1/2*k^4-k^2+1/2)*EllipticK(k)*k^2*(1-JacobiSN(u,k)^2)^(1/2)*((k^4-3*k^2+2)*EllipticK(k)-2*EllipticE(k)*(k^4-k^2+1))*JacobiSN(
u,k)*(1-JacobiSN(u,k)^2*k^2)^(1/2)-3/2*JacobiDN(u,k)*JacobiCN(u,k)*JacobiSN(u,k)*((k+1)^2*(k-1)^2*(k^8-2*k^6+11/2*k^4-3*k^2+2)*EllipticK(k)^2+2*(k+1)*(k^4-3/2*k^2+2)*(k-1)*(k^4-k^2+1)*EllipticE(k)*EllipticK(k)+2
*EllipticE(k)^2*(k^4-k^2+1)^2)*EllipticE(JacobiSN(u,k),k)^2+(-(k+1)*(k-1)*JacobiDN(u,k)*EllipticK(k)*JacobiCN(u,k)*((k^4-3*k^2+2)*EllipticK(k)-2*EllipticE(k)*(k^4-k^2+1))*(k^4-k^2+1)*JacobiSN(u,k)*EllipticF(
JacobiSN(u,k),k)+EllipticK(k)*k^4*((k^4-3*k^2+2)*EllipticK(k)-2*EllipticE(k)*(k^4-k^2+1))*(k^4-k^2+1)*JacobiSN(u,k)^6-3*k^2*((k^12-11/3*k^10+19/2*k^8-46/3*k^6+83/6*k^4-8*k^2+8/3)*EllipticK(k)^2+4/3*(k^2-2)*(k^4-
k^2+1)*(k^4-7/4*k^2+7/4)*EllipticE(k)*EllipticK(k)+2*EllipticE(k)^2*(k^4-k^2+1)^2)*JacobiSN(u,k)^4+((29/2*k^4-16*k^2+3*k^14-21/2*k^12+47/2*k^10-28*k^8+15/2*k^6+6)*EllipticK(k)^2+6*(k^12-10/3*k^10+17/3*k^8-4*k^6-\
11/6*k^4+25/6*k^2-2)*EllipticE(k)*EllipticK(k)+6*EllipticE(k)^2*(k^4-3/2*k^2+1)*(k^2+1)*(k^4-k^2+1))*JacobiSN(u,k)^2+3/2*u*(k+1)*(k-1)*JacobiDN(u,k)*JacobiCN(u,k)*(k^2-2)*((k^8-7/3*k^6+11/3*k^4-11/3*k^2+4/3)*
EllipticK(k)^2+2/3*EllipticE(k)*(k^6-3*k^4+9*k^2-5)*EllipticK(k)+2*EllipticE(k)^2*(k^4-k^2+1))*JacobiSN(u,k)-3/2*(k+1)^2*(k-1)^2*((k^8-3*k^6+6*k^4-6*k^2+2)*EllipticK(k)^2+2*EllipticE(k)*(k^6-2*k^4+4*k^2-2)*
EllipticK(k)+2*EllipticE(k)^2*(k^4-k^2+1)))*EllipticE(JacobiSN(u,k),k)+1/2*(k+1)*(k-1)*EllipticK(k)*((k^4-3*k^2+2)*EllipticK(k)-2*EllipticE(k)*(k^4-k^2+1))*((-2*k^6+2*k^4-2*k^2)*JacobiSN(u,k)^4+(2*k^6-k^4-k^2+2)
*JacobiSN(u,k)^2+JacobiCN(u,k)*JacobiDN(u,k)*u*(k-1)*(k+1)*(k^2-2)*JacobiSN(u,k)-k^4+2*k^2-1)*EllipticF(JacobiSN(u,k),k)-1/2*u*(k+1)*(k-1)*EllipticK(k)*k^4*((k^4-3*k^2+2)*EllipticK(k)-2*EllipticE(k)*(k^4-k^2+1))
*(k^2-2)*JacobiSN(u,k)^6+JacobiDN(u,k)*EllipticK(k)*k^4*JacobiCN(u,k)*((k^4-3*k^2+2)*EllipticK(k)-2*EllipticE(k)*(k^4-k^2+1))*(k^4-k^2+1)*JacobiSN(u,k)^5+3/2*u*(k+1)*(k-1)*((k^4+2)*(k-1)^2*(k+1)^2*EllipticK(k)^2
+(-2*k^4+6*k^2-4)*EllipticE(k)*EllipticK(k)+2*EllipticE(k)^2*(k^4-k^2+1))*k^2*(k^2-2)*JacobiSN(u,k)^4-3/2*JacobiDN(u,k)*k^2*JacobiCN(u,k)*((k^12-10/3*k^10+49/6*k^8-14*k^6+29/2*k^4-29/3*k^2+10/3)*EllipticK(k)^2+2
/3*(k^6-13/2*k^4+23/2*k^2-8)*(k^4-k^2+1)*EllipticE(k)*EllipticK(k)+2*EllipticE(k)^2*(k^4-k^2+1)^2)*JacobiSN(u,k)^3-3/2*u*(k+1)*(k-1)*((k^12-23/6*k^10+5*k^8-13/6*k^6-10/3*k^4+6*k^2-8/3)*EllipticK(k)^2+2/3*(k^8-2*
k^6+3/2*k^4+11/2*k^2-5)*(k^2-2)*EllipticE(k)*EllipticK(k)+2*(k^8+1/2*k^6-5/2*k^4+2*k^2-2)*EllipticE(k)^2)*JacobiSN(u,k)^2-3/8*JacobiDN(u,k)*((k+1)*(k-1)*((u^2-9/2)*k^10+(-20/3*u^2+49/6)*k^8+(17*u^2-20/3)*k^6+(-\
62/3*u^2+28/3)*k^4+(12*u^2-28/3)*k^2-8/3*u^2+6)*EllipticK(k)^2+2*(k^12+(2/3*u^2-8/3)*k^10+(-19/3*u^2+9/2)*k^8+(62/3*u^2-37/6)*k^6+(-91/3*u^2+14)*k^4+(62/3*u^2-35/3)*k^2-16/3*u^2+4)*EllipticE(k)*EllipticK(k)+14*(
(u^2+1/2)*k^8+(-18/7*u^2-9/14)*k^6+(19/7*u^2-2/7)*k^4+(-12/7*u^2+5/7)*k^2+4/7*u^2-1/7)*EllipticE(k)^2)*JacobiCN(u,k)*JacobiSN(u,k)+3/4*u*(k+1)^2*(k-1)^2*((k^8-13/3*k^6+22/3*k^4-20/3*k^2+8/3)*EllipticK(k)^2+2/3*
EllipticE(k)*(k^6-8*k^4+14*k^2-10)*EllipticK(k)+6*(k^4-1/3*k^2+2/3)*EllipticE(k)^2))*Delta(tau1)^3*H(tau1)^2*B*Gtilde/(k+1)^2/C^2/(k-1)^2/k^6/((k^4-k^2)*EllipticK(k)^2+2*EllipticE(k)*EllipticK(k)-2*EllipticE(k)^
2)

-1/3*Delta(tau1)^2*(-JacobiSN(u,k)*(1-JacobiSN(u,k)^2)^(1/2)*k^2*JacobiCN(u,k)*JacobiDN(u,k)*(k^4-k^2+1)*(1-JacobiSN(u,k)^2*k^2)^(1/2)-JacobiCN(u,k)*JacobiDN(u,k)*(k-1)*(k+1)*(k^4-k^2+1)*EllipticF(JacobiSN(u,k),
k)+3/2*k^2*JacobiCN(u,k)*JacobiDN(u,k)*(k^2+1)*EllipticE(JacobiSN(u,k),k)+(k^8-k^6+k^4)*JacobiSN(u,k)^5+(-k^8+3/2*k^6+3/2*k^4-k^2)*JacobiSN(u,k)^3-1/2*k^2*(k^2+1)^2*JacobiSN(u,k)+u*(k+1)*JacobiCN(u,k)*(k-1)*
JacobiDN(u,k)*(k^4+1/2*k^2+1))*JacobiSN(u,k)/k^2/(k-1)^2/(k+1)^2*C1
:

simp__cleaner - simp__cleanest:

# I forgot to apply this at the beginning the first time
eval(%, yt = 1/m*(1-m-E/K)):

expand(%):
simplify(%):

#print(%):
#quit:

simp__cleanerest :=
-6/135*Delta(tau1)*H(tau1)*m*Gtilde/C*(-2*(2*JacobiCN(u,k)*JacobiDN(u,k)*JacobiSN(u,k)*(m^2-m+1)*EllipticE(JacobiSN(u,k),k)+2*m*(m^2-m+1)*JacobiSN(u,k)^4-(1+m)*(2*m^2-3*m+2)*JacobiSN(u,k)^2
-JacobiCN(u,k)*JacobiDN(u,k)*u*(m-1)*(m-2)*JacobiSN(u,k)+(m-1)^2)*EllipticK(k)*m*(JacobiCN(u,k)^2)^(1/2)*(JacobiDN(u,k)^2)^(1/2)*((m-1)*(m-2)*EllipticK(k)-2*EllipticE(k)*(m^2-m+1))*JacobiSN(
u,k)-3*JacobiDN(u,k)*JacobiCN(u,k)*JacobiSN(u,k)*((m-1)^2*(2*m^4-4*m^3+11*m^2-6*m+4)*EllipticK(k)^2+2*(m-1)*(2*m^2-3*m+4)*(m^2-m+1)*EllipticE(k)*EllipticK(k)+4
*EllipticE(k)^2*(m^2-m+1)^2)*EllipticE(JacobiSN(u,k),k)^2+2*(2*(1-m)*JacobiDN(u,k)*EllipticK(k)*JacobiCN(u,k)*((m-1)*(m-2)*EllipticK(k)-2*EllipticE(k)*(m^2-m+1))*(m^2-m+1)*JacobiSN(u,k)*EllipticF(
JacobiSN(u,k),k)+2*EllipticK(k)*m^2*((m-1)*(m-2)*EllipticK(k)-2*EllipticE(k)*(m^2-m+1))*(m^2-m+1)*JacobiSN(u,k)^6-m*((6*m^6-22*m^5+57*m^4-92*m^3+83*m^2-48*m+16)*EllipticK(k)^2+2*(m-2)*(m^2-
m+1)*(4*m^2-7*m+7)*EllipticE(k)*EllipticK(k)+12*EllipticE(k)^2*(m^2-m+1)^2)*JacobiSN(u,k)^4+((29*m^2-32*m+6*m^7-21*m^6+47*m^5-56*m^4+15*m^3+12)*EllipticK(k)^2+2*(6*m^6-20*m^5+34*m^4-24*m^3-\
11*m^2+25*m-12)*EllipticE(k)*EllipticK(k)+6*EllipticE(k)^2*(2*m^2-3*m+2)*(m+1)*(m^2-m+1))*JacobiSN(u,k)^2+u*(m-1)*JacobiDN(u,k)*JacobiCN(u,k)*(m-2)*((3*m^4-7*m^3+11*m^2-11*m+4)*
EllipticK(k)^2+2*EllipticE(k)*(m^3-3*m^2+9*m-5)*EllipticK(k)+6*EllipticE(k)^2*(m^2-m+1))*JacobiSN(u,k)-3*(m-1)^2*((m^4-3*m^3+6*m^2-6*m+2)*EllipticK(k)^2+2*EllipticE(k)*(m^3-2*m^2+4*m-2)*
EllipticK(k)+2*EllipticE(k)^2*(m^2-m+1)))*EllipticE(JacobiSN(u,k),k)+2*(m-1)*EllipticK(k)*((m-1)*(m-2)*EllipticK(k)-2*EllipticE(k)*(m^2-m+1))*(-m*(2*m^2-2*m+2)*JacobiSN(u,k)^4+(2*m^3-m^2-m+2)
*JacobiSN(u,k)^2+JacobiCN(u,k)*JacobiDN(u,k)*u*(m-1)*(m-2)*JacobiSN(u,k)-(m-1)^2)*EllipticF(JacobiSN(u,k),k)-2*u*(m-1)*EllipticK(k)*m^2*((m^2-3*m+2)*EllipticK(k)-2*EllipticE(k)*(m^2-m+1))
*(m-2)*JacobiSN(u,k)^6+4*JacobiDN(u,k)*EllipticK(k)*m^2*JacobiCN(u,k)*((m-1)*(m-2)*EllipticK(k)-2*EllipticE(k)*(m^2-m+1))*(m^2-m+1)*JacobiSN(u,k)^5+6*u*(m-1)*((m^2+2)*(m-1)^2*EllipticK(k)^2
-2*(m-1)*(m-2)*EllipticE(k)*EllipticK(k)+2*EllipticE(k)^2*(m^2-m+1))*m*(m-2)*JacobiSN(u,k)^4-JacobiDN(u,k)*m*JacobiCN(u,k)*((6*m^6-20*m^5+49*m^4-84*m^3+87*m^2-58*m+20)*EllipticK(k)^2+
2*(2*m^3-13*m^2+23*m-16)*(m^2-m+1)*EllipticE(k)*EllipticK(k)+12*EllipticE(k)^2*(m^2-m+1)^2)*JacobiSN(u,k)^3-u*(m-1)*((6*m^6-23*m^5+30*m^4-13*m^3-20*m^2+36*m-16)*EllipticK(k)^2+2*(2*m^4-4*
m^3+3*m^2+11*m-10)*(m-2)*EllipticE(k)*EllipticK(k)+6*(2*m^4+m^3-5*m^2+4*m-4)*EllipticE(k)^2)*JacobiSN(u,k)^2-1/4*JacobiDN(u,k)*((m-1)*(3*(2*u^2-9)*m^5+(-40*u^2+49)*m^4+2*(51*u^2-20)*m^3+2*(-\
62*u^2+28)*m^2+2*(36*u^2-28)*m-16*u^2+36)*EllipticK(k)^2+2*(6*m^6+4*(u^2-4)*m^5+(-38*u^2+27)*m^4+(124*u^2-37)*m^3+2*(-91*u^2+42)*m^2+2*(62*u^2-35)*m-32*u^2+24)*EllipticE(k)*EllipticK(k)+6*(
7*(2*u^2+1)*m^4-9*(4*u^2+1)*m^3+2*(19*u^2-2)*m^2+2*(-12*u^2+5)*m+8*u^2-2)*EllipticE(k)^2)*JacobiCN(u,k)*JacobiSN(u,k)+u*(m-1)^2*((3*m^4-13*m^3+22*m^2-20*m+8)*EllipticK(k)^2+2*
EllipticE(k)*(m^3-8*m^2+14*m-10)*EllipticK(k)+6*(3*m^2-m+2)*EllipticE(k)^2))/(m-1)^2/m^3/(m*(m-1)*EllipticK(k)^2+2*EllipticE(k)*EllipticK(k)-2*EllipticE(k)^2)

-2*C/B*m/H(tau1)*JacobiSN(u,k)*
(-2*JacobiSN(u,k)*(JacobiCN(u,k)^2)^(1/2)*(JacobiDN(u,k)^2)^(1/2)*JacobiCN(u,k)*JacobiDN(u,k)*m*(m^2-m+1)-2*JacobiCN(u,k)*JacobiDN(u,k)*(m-1)*(m^2-m+1)*EllipticF(JacobiSN(u,k),k)
+3*m*JacobiCN(u,k)*JacobiDN(u,k)*(m+1)*EllipticE(JacobiSN(u,k),k)+2*m^2*(m^2-m+1)*JacobiSN(u,k)^5-m*(1+m)*(2-m)*(1-2*m)*JacobiSN(u,k)^3-m*(m+1)^2*JacobiSN(u,k)+u*(m-1)*JacobiCN(u,k)*
JacobiDN(u,k)*(2*m^2+m+2))/m/(m-1)^2*C1
:

simp__cleanerest - simp__cleanest:
eval(%, Delta = (tau1 -> sqrt(12*C/B*m/H(tau1)))):
expand(%):
simplify(%):
#print(%):
#quit:

# Orthogonalize homogeneous solutions

y1homA := (u -> JacobiCN(u,k)*JacobiDN(u,k)*JacobiSN(u,k)):
y1homB := (u ->
-8/(m-1)^2*(2*JacobiCN(u,k)*JacobiDN(u,k)*JacobiSN(u,k)*(m^2-m+1)*EllipticE(JacobiSN(u,k),k)+2*m*(m^2-m+1)*JacobiSN(u,k)^4+(-2*m^3+m^2+m-2)*JacobiSN(u,k)^2
-JacobiCN(u,k)*JacobiDN(u,k)*u*(m-1)*(m-2)*JacobiSN(u,k)+m^2-2*m+1)
+y1homA(u)
):

y1homC := (u ->
JacobiSN(u,k)*
(-2*JacobiSN(u,k)*(JacobiCN(u,k)^2)^(1/2)*(JacobiDN(u,k)^2)^(1/2)*JacobiCN(u,k)*JacobiDN(u,k)*m*(m^2-m+1)-2*JacobiCN(u,k)*JacobiDN(u,k)*(m-1)*(m^2-m+1)*EllipticF(JacobiSN(u,k),k)
+3*m*JacobiCN(u,k)*JacobiDN(u,k)*(m+1)*EllipticE(JacobiSN(u,k),k)+2*m^2*(m^2-m+1)*JacobiSN(u,k)^5-m*(1+m)*(2-m)*(1-2*m)*JacobiSN(u,k)^3-m*(m+1)^2*JacobiSN(u,k)+u*(m-1)*JacobiCN(u,k)*
JacobiDN(u,k)*(2*m^2+m+2))
):

K := EllipticK(k):
int(y1homB(u)*y1homA(u),u=-K..K):
eval(%, k=1/10):
simplify(%):

int(y1homC(u)*y1homA(u),u=-K..K):
simplify(%):

int(y1homC(u)*y1homB(u),u=-K..K):
eval(%, k=3/10):
simplify(%):

#print(%):
#quit:

# Remove homogeneous components from inhomogeneous term

y1inhom := (u ->
-2/135*(-(JacobiCN(u,k)*JacobiDN(u,k)*JacobiSN(u,k)*(k^4-k^2+1)*EllipticE(JacobiSN(u,k),k)+(k^6-k^4+k^2)*JacobiSN(u,k)^4+(-k^6+1/2*k^4+1/2*k^2-1
)*JacobiSN(u,k)^2-1/2*JacobiCN(u,k)*JacobiDN(u,k)*u*(k-1)*(k+1)*(k^2-2)*JacobiSN(u,k)+1/2*k^4-k^2+1/2)*EllipticK(k)*k^2*(1-JacobiSN(u,k)^2)^(1/2)*((k^4-3*k^2+2)*EllipticK(k)-2*EllipticE(k)*(k^4-k^2+1))*JacobiSN(
u,k)*(1-JacobiSN(u,k)^2*k^2)^(1/2)-3/2*JacobiDN(u,k)*JacobiCN(u,k)*JacobiSN(u,k)*((k+1)^2*(k-1)^2*(k^8-2*k^6+11/2*k^4-3*k^2+2)*EllipticK(k)^2+2*(k+1)*(k^4-3/2*k^2+2)*(k-1)*(k^4-k^2+1)*EllipticE(k)*EllipticK(k)+2
*EllipticE(k)^2*(k^4-k^2+1)^2)*EllipticE(JacobiSN(u,k),k)^2+(-(k+1)*(k-1)*JacobiDN(u,k)*EllipticK(k)*JacobiCN(u,k)*((k^4-3*k^2+2)*EllipticK(k)-2*EllipticE(k)*(k^4-k^2+1))*(k^4-k^2+1)*JacobiSN(u,k)*EllipticF(
JacobiSN(u,k),k)+EllipticK(k)*k^4*((k^4-3*k^2+2)*EllipticK(k)-2*EllipticE(k)*(k^4-k^2+1))*(k^4-k^2+1)*JacobiSN(u,k)^6-3*k^2*((k^12-11/3*k^10+19/2*k^8-46/3*k^6+83/6*k^4-8*k^2+8/3)*EllipticK(k)^2+4/3*(k^2-2)*(k^4-
k^2+1)*(k^4-7/4*k^2+7/4)*EllipticE(k)*EllipticK(k)+2*EllipticE(k)^2*(k^4-k^2+1)^2)*JacobiSN(u,k)^4+((29/2*k^4-16*k^2+3*k^14-21/2*k^12+47/2*k^10-28*k^8+15/2*k^6+6)*EllipticK(k)^2+6*(k^12-10/3*k^10+17/3*k^8-4*k^6-\
11/6*k^4+25/6*k^2-2)*EllipticE(k)*EllipticK(k)+6*EllipticE(k)^2*(k^4-3/2*k^2+1)*(k^2+1)*(k^4-k^2+1))*JacobiSN(u,k)^2+3/2*u*(k+1)*(k-1)*JacobiDN(u,k)*JacobiCN(u,k)*(k^2-2)*((k^8-7/3*k^6+11/3*k^4-11/3*k^2+4/3)*
EllipticK(k)^2+2/3*EllipticE(k)*(k^6-3*k^4+9*k^2-5)*EllipticK(k)+2*EllipticE(k)^2*(k^4-k^2+1))*JacobiSN(u,k)-3/2*(k+1)^2*(k-1)^2*((k^8-3*k^6+6*k^4-6*k^2+2)*EllipticK(k)^2+2*EllipticE(k)*(k^6-2*k^4+4*k^2-2)*
EllipticK(k)+2*EllipticE(k)^2*(k^4-k^2+1)))*EllipticE(JacobiSN(u,k),k)+1/2*(k+1)*(k-1)*EllipticK(k)*((k^4-3*k^2+2)*EllipticK(k)-2*EllipticE(k)*(k^4-k^2+1))*((-2*k^6+2*k^4-2*k^2)*JacobiSN(u,k)^4+(2*k^6-k^4-k^2+2)
*JacobiSN(u,k)^2+JacobiCN(u,k)*JacobiDN(u,k)*u*(k-1)*(k+1)*(k^2-2)*JacobiSN(u,k)-k^4+2*k^2-1)*EllipticF(JacobiSN(u,k),k)-1/2*u*(k+1)*(k-1)*EllipticK(k)*k^4*((k^4-3*k^2+2)*EllipticK(k)-2*EllipticE(k)*(k^4-k^2+1))
*(k^2-2)*JacobiSN(u,k)^6+JacobiDN(u,k)*EllipticK(k)*k^4*JacobiCN(u,k)*((k^4-3*k^2+2)*EllipticK(k)-2*EllipticE(k)*(k^4-k^2+1))*(k^4-k^2+1)*JacobiSN(u,k)^5+3/2*u*(k+1)*(k-1)*((k^4+2)*(k-1)^2*(k+1)^2*EllipticK(k)^2
+(-2*k^4+6*k^2-4)*EllipticE(k)*EllipticK(k)+2*EllipticE(k)^2*(k^4-k^2+1))*k^2*(k^2-2)*JacobiSN(u,k)^4-3/2*JacobiDN(u,k)*k^2*JacobiCN(u,k)*((k^12-10/3*k^10+49/6*k^8-14*k^6+29/2*k^4-29/3*k^2+10/3)*EllipticK(k)^2+2
/3*(k^6-13/2*k^4+23/2*k^2-8)*(k^4-k^2+1)*EllipticE(k)*EllipticK(k)+2*EllipticE(k)^2*(k^4-k^2+1)^2)*JacobiSN(u,k)^3-3/2*u*(k+1)*(k-1)*((k^12-23/6*k^10+5*k^8-13/6*k^6-10/3*k^4+6*k^2-8/3)*EllipticK(k)^2+2/3*(k^8-2*
k^6+3/2*k^4+11/2*k^2-5)*(k^2-2)*EllipticE(k)*EllipticK(k)+2*(k^8+1/2*k^6-5/2*k^4+2*k^2-2)*EllipticE(k)^2)*JacobiSN(u,k)^2-3/8*JacobiDN(u,k)*((k+1)*(k-1)*((u^2-9/2)*k^10+(-20/3*u^2+49/6)*k^8+(17*u^2-20/3)*k^6+(-\
62/3*u^2+28/3)*k^4+(12*u^2-28/3)*k^2-8/3*u^2+6)*EllipticK(k)^2+2*(k^12+(2/3*u^2-8/3)*k^10+(-19/3*u^2+9/2)*k^8+(62/3*u^2-37/6)*k^6+(-91/3*u^2+14)*k^4+(62/3*u^2-35/3)*k^2-16/3*u^2+4)*EllipticE(k)*EllipticK(k)+14*(
(u^2+1/2)*k^8+(-18/7*u^2-9/14)*k^6+(19/7*u^2-2/7)*k^4+(-12/7*u^2+5/7)*k^2+4/7*u^2-1/7)*EllipticE(k)^2)*JacobiCN(u,k)*JacobiSN(u,k)+3/4*u*(k+1)^2*(k-1)^2*((k^8-13/3*k^6+22/3*k^4-20/3*k^2+8/3)*EllipticK(k)^2+2/3*
EllipticE(k)*(k^6-8*k^4+14*k^2-10)*EllipticK(k)+6*(k^4-1/3*k^2+2/3)*EllipticE(k)^2))*Delta(tau1)^3*H(tau1)^2*B*Gtilde/(k+1)^2/C^2/(k-1)^2/k^6/((k^4-k^2)*EllipticK(k)^2+2*EllipticE(k)*EllipticK(k)-2*EllipticE(k)^
2)
):

int(y1homC(u)*y1inhom(u),u=-K..K):
eval(%, k=3/10):
simplify(%):

#print(%):
#quit:

Digits := 30:

m := k^2:

with(DEtools):

KdVB := A*diff(y(x,t),t) + F*diff(y(x,t),x) +
        B*y(x,t)*diff(y(x,t),x) + C*diff(y(x,t),x$3) =
        G*diff(y(x,t),x$2):

# Factor out delta from small G
KdVB := eval(KdVB, G = Gtilde*delta):

# Replace t with multiple timescales
multipleScales := {
  D(tau0)(t) = 1,
  D(tau1)(t) = delta
}:

# Make y a function of multiple timescales
KdVB := eval(convert(KdVB,D), {
  y = ((x,t) -> Y(x,tau0(t),tau1(t)))
}):

# Perform a change of variables
KdVB := PDEtools:-dsubs(multipleScales, KdVB):

# Change multiple timescales functions to multiple timescale constants
# for simplicity
KdVB := eval(KdVB, {
  tau0=(t->tau0),
  tau1=(t->tau1)
}):

# Expand Y in perturbation series
KdVB := eval(KdVB,
  Y = ((x,tau0,tau1) -> Y0(x,tau0,tau1) + delta*Y1(x,tau0,tau1))
):

# Only keep terms to order delta
KdVB := convert(taylor(lhs(KdVB)-rhs(KdVB),delta=0,2),polynom)=0:

# Boost into co-moving frame
# x,tau0 -> Xi = x - int(v1(tau1),tau1)/delta,Tau0
# so that the dependent variables don't depend on new fast time Tau0
KdVB := eval(KdVB, {
  Y0 = ((x,tau0,tau1) -> y0(Xi(x,tau0,tau1),tau1)),
  Y1 = ((x,tau0,tau1) -> y1(Xi(x,tau0,tau1),tau1))
}):

# When using multiple scales analysis, though we treat the multiple
# scales as independent, occasionally they will not commute. That is the
# case here, since we want
# diff(diff(Xi(x,tau0,tau1),tau0),tau1) = diff(-v(tau1),tau1) != 0
# but we also want
# diff(diff(Xi(x,tau0,tau1),tau1),tau0) = diff(0,tau0) = 0
# However, for some reason, Maple can't simplify the noncommutative
# expressions. So, we will simply allow them to commute, which should be
# find since we do not have any diff(diff(...,tau0),tau1) operators
# appearing at this order in the perturbation expansion
#with(Physics):
#Setup(noncommutativeprefix={tau}):

# Evaluate Xi = x - int(v1(tau1),tau1)/delta
# Here, we want the time dependence on tau1 to only enter through its
# dependence on diff(Xi(x,tau0,tau1),tau0) = -va(tau1), but we do not
# want a direct derivative diff(Xi(x,tau0,tau1),tau1) to yield a nonzero
# result. Hence, why we made tau0 and tau1 noncommutative
Xi__def := {
  D[1](Xi)(x,tau0,tau1) = 1,
  D[2](Xi)(x,tau0,tau1) = -v1(tau1),
  D[3](Xi)(x,tau0,tau1) = 0
}:
KdVB := PDEtools:-dsubs(Xi__def, KdVB):

# Change multiple timescales functions to multiple timescale constants
# for simplicity
KdVB := eval(KdVB, {
  Xi=((x,tau0,tau1)->Xi(tau1))
}):


## Check that multiple scales on KdVB gives L0 and L1 operators

L0 := (-v1(tau1)*A+F)*DXi + B*y0(Xi)*DXi + C*DXi^3:
L1 := (-v1(tau1)*A+F)*DXi + B*(y0(Xi)*DXi + diff(y0(Xi),Xi)) + C*DXi^3:

L0RHS := 0:
# For some reason, noncommutatitve variables cause the
# D[2](y0)(Xi(x,tau0,tau1),tau1) to pickup an extra factor of 4
L1RHS := -A*D[2](y0)(Xi(x,tau0,tau1),tau1) + Gtilde*D[1,1](y0)(Xi(x,tau0,tau1),tau1):
# Evaluate Xi = x - v1(tau1)*tau0
L1RHS := eval(convert(L1RHS,D), Xi__def):
# Change multiple timescales functions to multiple timescale constants
# for simplicity
L1RHS := eval(L1RHS, {
  Xi=((x,tau0,tau1)->Xi(tau1))
}):

# Generate leading order equation
diffop2de(L0, [DXi,Xi], y0(Xi)):
# Convert to PDE
eval(%, y0 = (Xi -> y0(Xi,tau1))):
# Incorporate tau1 dependence in Xi
eval(%, Xi = Xi(tau1)):
# Compare to leading order terms in KdVB
L0eqn := convert(% = L0RHS,D):
% - (coeff(expand(lhs(KdVB)-rhs(KdVB)),delta,0)=0):
convert(%,D):
expand(lhs(%)-rhs(%)):
CodeTools:-Test(%, 0, label="Verify L0 represents leading order KdVB", quiet=true):

# Generate first order corrections
diffop2de(L1, [DXi,Xi], y1(Xi)):
# Convert to PDE
eval(%, {
  y0 = (Xi -> y0(Xi,tau1)),
  y1 = (Xi -> y1(Xi,tau1))
}):
# Incorporate tau1 dependence in Xi
eval(%, Xi = Xi(tau1)):
# Compare to leading order terms in KdVB
L1eqn := convert(% = L1RHS,D):
% - (coeff(expand(lhs(KdVB)-rhs(KdVB)),delta,1)=0):
convert(%,D):
expand(lhs(%)-rhs(%)):
CodeTools:-Test(%, 0, label="Verify L1 represents first order correction KdVB", quiet=true):

## Check that L0 and -L1 are adjoints

# Maple defines its adjoint with a negative sign
L0__adjoint := -adjoint(L0, [DXi,Xi]):

# Check that L0 and -L1 are adjoints
L1 - (-L0__adjoint):
expand(%):
CodeTools:-Test(%, 0, label="Verify adjoint operators", quiet=true):




### Cnoidal wave

sols := {
  y0 = ((Xi,tau1) -> H(tau1)*sech(sqrt(B*H(tau1)/12/C)*Xi)^2),
  Delta = (tau1 -> sqrt(12*C/B/H(tau1))),
  v1 = (tau1 -> B/3/A*H(tau1)+F/A)
}:

eval(L0eqn, sols):
simplify(lhs(%)-rhs(%)):
CodeTools:-Test(%, 0, label="Verify y0 is a solution to leading order equation", quiet=true):

## Check that H(tau1) solves compatibility equation

compat__integrand := y0(Xi(tau1),tau1)*L1RHS:
# Add H to solution
compat__sols := {H = (tau1 -> H0/(1+tau1/td)), td = 45/4*A*C/Gtilde/B/H0}:
# Substitute solution
compat__integrand := eval(compat__integrand, sols):
compat__integrand := eval['recurse'](compat__integrand, compat__sols):

# Remove time-dependence from Xi so we can integrate
compat__integrand := eval(compat__integrand, Xi = (tau1 -> Xi)):
# Integrate
compat := int(compat__integrand, Xi=-infinity..infinity) = 0:
compat := simplify(lhs(compat)-rhs(compat)) assuming positive:
CodeTools:-Test(%, 0, label="Verify H(tau1) solution solves compatibility equation", quiet=true):

assumptions := {A::positive, Gtilde::positive, tau1::positive,
        # sign(H0) = sign(B*C), but Maple has a hard time simplifying
        # that, so choose sign(B) = sign(C) = sign(H0) =1 for simplicity
        B::positive, C::positive, H0::positive}:

## Check that we evaluated the inhomogeneous term correctly

L1inhom__simp := 1/90*Gtilde*B/C*H(tau1)^2*sech(Xi(tau1)/Delta(tau1))^2*(
        38 -45*sech(Xi(tau1)/Delta(tau1))^2
        -8*(Xi(tau1)/Delta(tau1))*tanh(Xi(tau1)/Delta(tau1))):

% - rhs(L1eqn):

eval(%, sols):
eval['recurse'](%, compat__sols):
expand(%):
simplify(%) assuming op(assumptions):
CodeTools:-Test(%, 0, label="Check that we evaluated the inhomogenous term cormectly", quiet=true):

## Check that L1 can be factored

# Use constant Xi so we can do change of variables
L1eqn__factored := B*H(tau1)*(Delta(tau1)^2/12*D[1,1](y1)(Xi,tau1)
        +(sech(Xi/Delta(tau1))^2-1/3)*y1(Xi,tau1)) =
        Delta(tau1)/90*Gtilde*B/C*H(tau1)^2*(
        4*tanh(Xi/Delta(tau1))
        +4*(Xi/Delta(tau1))*sech(Xi/Delta(tau1))^2
        -15*tanh(Xi/Delta(tau1))*sech(Xi/Delta(tau1))^2)+C*C1:

# Convert from u to Xi/Delta
diff(L1eqn__factored,Xi):
convert(%, D):
# Replace Xi with its function definitions
eval(%, {Xi = Xi(tau1)}):

# Check that L1eqn__factored is correct
% -  L1eqn:
eval(%, sols):
eval['recurse'](%, compat__sols):
expand(lhs(%)-rhs(%)):
simplify(%) assuming op(assumptions):
CodeTools:-Test(%, 0, label="Check that L1 equation is factored correctly", quiet=true):

## Check that y1hom are homogenous solutions to L1eqn
L1hom := lhs(L1eqn) = 0:

y1homA := ((Xi,tau1) -> tanh(Xi/Delta(tau1))*sech(Xi/Delta(tau1))^2):
y1homB := ((Xi,tau1) -> -15*sech(Xi/Delta(tau1))^2*(1
        -Xi/Delta(tau1)*tanh(Xi/Delta(tau1)))+2*cosh(Xi/Delta(tau1))^2+5):

eval(L1hom, y1=y1homA):
eval(%, sols):
eval['recurse'](%, compat__sols):
expand(lhs(%)-rhs(%)):
simplify(%) assuming op(assumptions):
CodeTools:-Test(%, 0, label="Check that first y1 homogenous solution is correct", quiet=true):

eval(L1hom, y1=y1homB):
eval(%, sols):
eval['recurse'](%, compat__sols):
expand(lhs(%)-rhs(%)):
simplify(%) assuming op(assumptions):
CodeTools:-Test(%, 0, label="Check that second y1 homogenous solution is correct", quiet=true):

## Check that the Wronskian is evaluated correctly

# Simplified Wronskian
W := (tau1 -> 8/Delta(tau1)):

# Calculate the Wronskian
y1homA(Xi(tau1),tau1)*D[1](y1homB)(Xi(tau1),tau1)- y1homB(Xi(tau1),tau1)*D[1](y1homA)(Xi(tau1),tau1):

# Check that the Wronskian is what we expect
% - W(tau1):
simplify(%):
CodeTools:-Test(%, 0, label="Check that the Wronskian is evaluated correctly", quiet=true):

## Check that y1inhom is the inhomogeneous solution is what we expect
f := unapply(rhs(L1eqn__factored/C), (Xi,tau1)):

# Calculate inhomogenous solution
y1inhom := -y1homA(Xi,tau1)*int(f(Xi,tau1)*y1homB(Xi,tau1)/W(tau1),Xi)
        +y1homB(Xi,tau1)*int(f(Xi,tau1)*y1homA(Xi,tau1)/W(tau1),Xi):

# Give cleaner version of solution
y1inhom__simp := (-8*tanh(u)-4*tanh(u)*sech(u)^2*u^2+8*sech(u)^2*u-2*tanh(u)*sech(u)^2)
*Delta(tau1)/60*Gtilde/C*H(tau1)
+3/4*C/B/H(tau1)*((-12*u-15)*tanh(u)*sech(u)^2-4+12*sech(u)^2)*C1:

# Replace u with Xi/Delta(tau1)
y1inhom__simp := eval(y1inhom__simp, u=Xi/Delta(tau1)):

# Check that cleaner solution matches calculated solution
y1inhom__simp - y1inhom:
eval(%, sols):
convert(%, exp):
simplify(%):
CodeTools:-Test(%, 0, label="Check that y1 inhomogeneous solution is what we expect", quiet=true):

## Check that we combined and simplified the complete y1 solution correctly

# The C1 term is a free constant; in otherwords, it is our third
# homogeneous solution
coeff(y1inhom__simp, C1):
# Simplify by factoring out components of other homonogenous solutions
%*5/6*B*H(tau1)/C + 1/2*y1homB(Xi,tau1) + 75/8*y1homA(Xi,tau1):
expand(%):
simplify(%):
y1homC := unapply(%, (Xi,tau1)):

# Remove C1 from inhomogeneous solution
y1inhom__simp := eval(y1inhom__simp, C1=0):

# Simplify y1homB by factoring out the part proportional to y1homC
(y1homB(Xi,tau1) - 2*y1homC(Xi,tau1))/5:
y1homB := unapply(%, (Xi,tau1)):

y1__full := C1*y1homA(Xi,tau1) + C2*y1homB(Xi,tau1) + C3*y1homC(Xi,tau1) +
        y1inhom__simp + 2*y1homA(Xi,tau1)*Delta(tau1)/60*Gtilde/C*H(tau1):

y1__clean := C1*sech(u)^2*tanh(u) + C2*(-3*sech(u)^2*(1-u*tanh(u))+1)
        + C3*cosh(u)^2
        +(sech(u)^2*u*(2-u*tanh(u))-2*tanh(u))*Delta(tau1)/15*Gtilde/C*H(tau1):
# Replace u with Xi/Delta(tau1)
y1__clean := eval(y1__clean, u=Xi/Delta(tau1)):

y1__full - y1__clean:
expand(%):
CodeTools:-Test(%, 0, label="Check that the complete y1 solution is simplified correctly", quiet=true):

## Check that the complete y1 is the solution to L1eqn
y1 = unapply(y1__clean, (Xi,tau1)):

# Insert into L1eqn
eval(L1eqn, %):

# Insert lower order solutions
eval(%, sols):
eval['recurse'](%, compat__sols):
# Simplify
expand(lhs(%)-rhs(%)):
simplify(%) assuming op(assumptions):
CodeTools:-Test(%, 0, label="Check that y1 is the solution L1 equation", quiet=true):











### Cnoidal wave
E := EllipticE(k):
K := EllipticK(k):
m := k^2:

sols := {
  yt = 1/m*(1-m-E/K),
  y0 = ((Xi,tau1) -> H(tau1)/m*(1-m-E/K)
        +H(tau1)*JacobiCN(sqrt(B*H(tau1)/12/C/m)*Xi, k)^2),
  Delta = (tau1 -> sqrt(12*C/B*m/H(tau1))),
  v1 = (tau1 -> 2/3*H(tau1)/m*B/A*(1-1/2*m-3/2*E/K)+F/A)
}:

eval(L0eqn, sols):
simplify(lhs(%)-rhs(%)):
CodeTools:-Test(%, 0, label="Verify y0 is a solution to leading order equation", quiet=true):

## Check that we have the correct compatibility equation
compat__integrand := y0(Xi(tau1),tau1)*L1RHS:
# Add H to solution
compat__pde := D(H)(tau1) = -4/45*Gtilde*B/A/C*H(tau1)^2/m*(-m^2+3*m-2+2*(m^2-m+1)*E/K)/(m^2-m+2*E/K-2*E^2/K^2):
# Substitute solution
compat__integrand := eval(compat__integrand, sols):
# Replace H(tau1) derivatives with compat pde
compat__integrand := PDEtools:-dsubs(compat__pde, compat__integrand):

# Remove time-dependence from Xi so we can integrate
compat__integrand := eval(compat__integrand, Xi = (tau1 -> Xi)):

# Replace Xi with u=Xi/Delta(tau1)
compat__integrand := eval(compat__integrand, Xi = u*Delta(tau1)):

# Integrate
compat := int(compat__integrand, u=-K..K) = 0:

# Evaluate factor of Delta(tau1) we introduced
compat := eval(compat, sols):

# Can't simplify on its own; check a specific case
compat := eval(compat, {A=8,B=3,C=5,Gtilde=6,H=(t->2),tau1=7, k=0.35}):

compat := simplify(lhs(compat)-rhs(compat)):
# Check that it is accurate to within 1e-10
abs(compat - 0) < 1e-10:
evalb(%):
CodeTools:-Test(%, true, label="Verify that we have the correct compatibility equation", quiet=true):

## Check that H(tau1) solves compatibility equation

# Add H to solution
compat__sols := {H = (tau1 -> H0/(1+tau1/td)),
        td = 45/4*A*C/Gtilde/B*m/H0*(m^2-m+2*E/K-2*E^2/K^2)/(-m^2+3*m-2+2*(m^2-m+1)*E/K)}:

# Substitute sols into compat pde
eval['recurse'](compat__pde, compat__sols):

# Simplify
lhs(%) - rhs(%):
CodeTools:-Test(%, 0, label="Verify H(tau1) solution solves compatibility equation", quiet=true):

assumptions := {A::positive, Gtilde::positive, tau1::positive,
        # sign(H0) = sign(B*C), but Maple has a hard time simplifying
        # that, so choose sign(B) = sign(C) = sign(H0) =1 for simplicity
        B::positive, C::positive, H0::positive, k>=0, k<=1, Xi::real}:

## Check that we evaluated the inhomogeneous term correctly

L1inhom__simp := -A*D(H)(tau1)*(
        -Xi(tau1)/Delta(tau1)*JacobiCN(Xi(tau1)/Delta(tau1),k)*
                JacobiDN(Xi(tau1)/Delta(tau1),k)*JacobiSN(Xi(tau1)/Delta(tau1),k)
        +1/H(tau1)*y0(Xi(tau1),tau1))
        +2*Gtilde/Delta(tau1)^2*H(tau1)*(
                -JacobiCN(Xi(tau1)/Delta(tau1),k)^2*JacobiDN(Xi(tau1)/Delta(tau1),k)^2
                +JacobiDN(Xi(tau1)/Delta(tau1),k)^2*JacobiSN(Xi(tau1)/Delta(tau1),k)^2
                +m*JacobiSN(Xi(tau1)/Delta(tau1),k)^2*JacobiCN(Xi(tau1)/Delta(tau1),k)^2
        ):

% - rhs(L1eqn):

eval(%, sols):
eval['recurse'](%, compat__sols):
expand(%):
# It seems there are some square roots which make simplifying tricky;
# just use the symbolic option
simplify(%,symbolic) assuming op(assumptions):
CodeTools:-Test(%, 0, label="Check that we evaluated the inhomogenous term cormectly", quiet=true):

## Check that L1 can be factored

# Use constant Xi so we can do change of variables
L1eqn__factored := B*H(tau1)/m*(Delta(tau1)^2/12*D[1,1](y1)(Xi,tau1)
        +(m*JacobiCN(Xi/Delta(tau1),k)^2+1/3-2/3*m)*y1(Xi,tau1)) =
        -A*Delta(tau1)*D(H)(tau1)*(1/2*Xi/Delta(tau1)*JacobiCN(Xi/Delta(tau1),k)^2
                +Xi/Delta(tau1)*yt + 1/2/m*(
                        EllipticE(JacobiSN(Xi/Delta(tau1),k),k)-Xi/Delta(tau1)*(1-m)))
        -Gtilde*Delta(tau1)*B/6/C*H(tau1)^2/m*JacobiCN(Xi/Delta(tau1),k)*
                JacobiSN(Xi/Delta(tau1),k)*JacobiDN(Xi/Delta(tau1),k)
        +C*C1:

# Convert from u to Xi/Delta
diff(L1eqn__factored,Xi):
convert(%, D):
# Replace Xi with its function definitions
eval(%, {Xi = Xi(tau1)}):

# Check that L1eqn__factored is correct
% -  L1eqn:
eval(%, sols):
eval['recurse'](%, compat__sols):
expand(lhs(%)-rhs(%)):
# It seems there are some square roots which make simplifying tricky;
# just use the symbolic option
simplify(%,symbolic) assuming op(assumptions):
CodeTools:-Test(%, 0, label="Check that L1 equation is factored correctly", quiet=true):

## Check that y1hom are homogenous solutions to L1eqn
L1hom := lhs(L1eqn) = 0:

y1homA := (u -> JacobiCN(u,k)*JacobiDN(u,k)*JacobiSN(u,k)):
y1homB := (u ->
-8/(m-1)^2*(2*JacobiCN(u,k)*JacobiDN(u,k)*JacobiSN(u,k)*(m^2-m+1)*EllipticE(JacobiSN(u,k),k)+2*m*(m^2-m+1)*JacobiSN(u,k)^4+(-2*m^3+m^2+m-2)*JacobiSN(u,k)^2
-JacobiCN(u,k)*JacobiDN(u,k)*u*(m-1)*(m-2)*JacobiSN(u,k)+m^2-2*m+1)
):

# Convert from u to Xi/Delta(tau1)
y1homA := unapply(y1homA(Xi/Delta(tau1)), (Xi,tau1)):
y1homB := unapply(y1homB(Xi/Delta(tau1)), (Xi,tau1)):

eval(L1hom, y1=y1homA):
eval(%, sols):
eval['recurse'](%, compat__sols):
expand(lhs(%)-rhs(%)):
# It seems there are some square roots which make simplifying tricky;
# just use the symbolic option
simplify(%,symbolic) assuming op(assumptions):
CodeTools:-Test(%, 0, label="Check that first y1 homogenous solution is correct", quiet=true):

eval(L1hom, y1=y1homB):
eval(%, sols):
eval['recurse'](%, compat__sols):
expand(lhs(%)-rhs(%)):
# It seems there are some square roots which make simplifying tricky;
# just use the symbolic option
simplify(%, symbolic) assuming op(assumptions):
CodeTools:-Test(%, 0, label="Check that second y1 homogenous solution is correct", quiet=true):

## Check that the Wronskian is evaluated correctly

# Simplified Wronskian
W := (tau1 -> 8/Delta(tau1)):

# Calculate the Wronskian
y1homA(Xi(tau1),tau1)*D[1](y1homB)(Xi(tau1),tau1)- y1homB(Xi(tau1),tau1)*D[1](y1homA)(Xi(tau1),tau1):

# Check that the Wronskian is what we expect
% - W(tau1):
simplify(%):
CodeTools:-Test(%, 0, label="Check that the Wronskian is evaluated correctly", quiet=true):

## Check that y1inhom is the inhomogeneous solution
y1inhom__simp :=
-6/135*Delta(tau1)*H(tau1)*m*Gtilde/C*(-2*(2*JacobiCN(u,k)*JacobiDN(u,k)*JacobiSN(u,k)*(m^2-m+1)*EllipticE(JacobiSN(u,k),k)+2*m*(m^2-m+1)*JacobiSN(u,k)^4-(1+m)*(2*m^2-3*m+2)*JacobiSN(u,k)^2
-JacobiCN(u,k)*JacobiDN(u,k)*u*(m-1)*(m-2)*JacobiSN(u,k)+(m-1)^2)*EllipticK(k)*m*(JacobiCN(u,k)^2)^(1/2)*(JacobiDN(u,k)^2)^(1/2)*((m-1)*(m-2)*EllipticK(k)-2*EllipticE(k)*(m^2-m+1))*JacobiSN(
u,k)-3*JacobiDN(u,k)*JacobiCN(u,k)*JacobiSN(u,k)*((m-1)^2*(2*m^4-4*m^3+11*m^2-6*m+4)*EllipticK(k)^2+2*(m-1)*(2*m^2-3*m+4)*(m^2-m+1)*EllipticE(k)*EllipticK(k)+4
*EllipticE(k)^2*(m^2-m+1)^2)*EllipticE(JacobiSN(u,k),k)^2+2*(2*(1-m)*JacobiDN(u,k)*EllipticK(k)*JacobiCN(u,k)*((m-1)*(m-2)*EllipticK(k)-2*EllipticE(k)*(m^2-m+1))*(m^2-m+1)*JacobiSN(u,k)*EllipticF(
JacobiSN(u,k),k)+2*EllipticK(k)*m^2*((m-1)*(m-2)*EllipticK(k)-2*EllipticE(k)*(m^2-m+1))*(m^2-m+1)*JacobiSN(u,k)^6-m*((6*m^6-22*m^5+57*m^4-92*m^3+83*m^2-48*m+16)*EllipticK(k)^2+2*(m-2)*(m^2-
m+1)*(4*m^2-7*m+7)*EllipticE(k)*EllipticK(k)+12*EllipticE(k)^2*(m^2-m+1)^2)*JacobiSN(u,k)^4+((29*m^2-32*m+6*m^7-21*m^6+47*m^5-56*m^4+15*m^3+12)*EllipticK(k)^2+2*(6*m^6-20*m^5+34*m^4-24*m^3-\
11*m^2+25*m-12)*EllipticE(k)*EllipticK(k)+6*EllipticE(k)^2*(2*m^2-3*m+2)*(m+1)*(m^2-m+1))*JacobiSN(u,k)^2+u*(m-1)*JacobiDN(u,k)*JacobiCN(u,k)*(m-2)*((3*m^4-7*m^3+11*m^2-11*m+4)*
EllipticK(k)^2+2*EllipticE(k)*(m^3-3*m^2+9*m-5)*EllipticK(k)+6*EllipticE(k)^2*(m^2-m+1))*JacobiSN(u,k)-3*(m-1)^2*((m^4-3*m^3+6*m^2-6*m+2)*EllipticK(k)^2+2*EllipticE(k)*(m^3-2*m^2+4*m-2)*
EllipticK(k)+2*EllipticE(k)^2*(m^2-m+1)))*EllipticE(JacobiSN(u,k),k)+2*(m-1)*EllipticK(k)*((m-1)*(m-2)*EllipticK(k)-2*EllipticE(k)*(m^2-m+1))*(-m*(2*m^2-2*m+2)*JacobiSN(u,k)^4+(2*m^3-m^2-m+2)
*JacobiSN(u,k)^2+JacobiCN(u,k)*JacobiDN(u,k)*u*(m-1)*(m-2)*JacobiSN(u,k)-(m-1)^2)*EllipticF(JacobiSN(u,k),k)-2*u*(m-1)*EllipticK(k)*m^2*((m^2-3*m+2)*EllipticK(k)-2*EllipticE(k)*(m^2-m+1))
*(m-2)*JacobiSN(u,k)^6+4*JacobiDN(u,k)*EllipticK(k)*m^2*JacobiCN(u,k)*((m-1)*(m-2)*EllipticK(k)-2*EllipticE(k)*(m^2-m+1))*(m^2-m+1)*JacobiSN(u,k)^5+6*u*(m-1)*((m^2+2)*(m-1)^2*EllipticK(k)^2
-2*(m-1)*(m-2)*EllipticE(k)*EllipticK(k)+2*EllipticE(k)^2*(m^2-m+1))*m*(m-2)*JacobiSN(u,k)^4-JacobiDN(u,k)*m*JacobiCN(u,k)*((6*m^6-20*m^5+49*m^4-84*m^3+87*m^2-58*m+20)*EllipticK(k)^2+
2*(2*m^3-13*m^2+23*m-16)*(m^2-m+1)*EllipticE(k)*EllipticK(k)+12*EllipticE(k)^2*(m^2-m+1)^2)*JacobiSN(u,k)^3-u*(m-1)*((6*m^6-23*m^5+30*m^4-13*m^3-20*m^2+36*m-16)*EllipticK(k)^2+2*(2*m^4-4*
m^3+3*m^2+11*m-10)*(m-2)*EllipticE(k)*EllipticK(k)+6*(2*m^4+m^3-5*m^2+4*m-4)*EllipticE(k)^2)*JacobiSN(u,k)^2-1/4*JacobiDN(u,k)*((m-1)*(3*(2*u^2-9)*m^5+(-40*u^2+49)*m^4+2*(51*u^2-20)*m^3+2*(-\
62*u^2+28)*m^2+2*(36*u^2-28)*m-16*u^2+36)*EllipticK(k)^2+2*(6*m^6+4*(u^2-4)*m^5+(-38*u^2+27)*m^4+(124*u^2-37)*m^3+2*(-91*u^2+42)*m^2+2*(62*u^2-35)*m-32*u^2+24)*EllipticE(k)*EllipticK(k)+6*(
7*(2*u^2+1)*m^4-9*(4*u^2+1)*m^3+2*(19*u^2-2)*m^2+2*(-12*u^2+5)*m+8*u^2-2)*EllipticE(k)^2)*JacobiCN(u,k)*JacobiSN(u,k)+u*(m-1)^2*((3*m^4-13*m^3+22*m^2-20*m+8)*EllipticK(k)^2+2*
EllipticE(k)*(m^3-8*m^2+14*m-10)*EllipticK(k)+6*(3*m^2-m+2)*EllipticE(k)^2))/(m-1)^2/m^3/(m*(m-1)*EllipticK(k)^2+2*EllipticE(k)*EllipticK(k)-2*EllipticE(k)^2)

-2*C/B*m/H(tau1)*JacobiSN(u,k)*
(-2*JacobiSN(u,k)*(JacobiCN(u,k)^2)^(1/2)*(JacobiDN(u,k)^2)^(1/2)*JacobiCN(u,k)*JacobiDN(u,k)*m*(m^2-m+1)-2*JacobiCN(u,k)*JacobiDN(u,k)*(m-1)*(m^2-m+1)*EllipticF(JacobiSN(u,k),k)
+3*m*JacobiCN(u,k)*JacobiDN(u,k)*(m+1)*EllipticE(JacobiSN(u,k),k)+2*m^2*(m^2-m+1)*JacobiSN(u,k)^5-m*(1+m)*(2-m)*(1-2*m)*JacobiSN(u,k)^3-m*(m+1)^2*JacobiSN(u,k)+u*(m-1)*JacobiCN(u,k)*
JacobiDN(u,k)*(2*m^2+m+2))/m/(m-1)^2*C1
:

# Replace u with Xi/Delta(tau1)
y1inhom__simp := eval(y1inhom__simp, u=Xi/Delta(tau1)):

y1 = unapply(y1inhom__simp, (Xi,tau1)):

# Insert into L1eqn
eval(L1eqn, %):

# Insert lower order solutions
eval(%, sols):
eval['recurse'](%, compat__sols):

# Simplify
expand(lhs(%)-rhs(%)):

eval(%, {A=8, Gtilde=3, B=5, C=7, H0=4, Xi = (x->9), tau1=2, C1=8, k=0.45}):
evalf(%):

# Check that it is accurate to within 1e-10
abs(% - 0) < 1e-10:
evalb(%):

CodeTools:-Test(%, true, label="Check that y1 is the inhomogenous solution L1 equation", quiet=true):

## Check that we combined and simplified the complete y1 solution correctly

# The C1 term is a free constant; in otherwords, it is our third
# homogeneous solution
coeff(y1inhom__simp, C1):
# Simplify by removing prefactors
%/(-2*C/B*m/H(tau1)/m/(m-1)^2):
y1homC := unapply(%, (Xi,tau1)):

# Remove C1 from inhomogeneous solution
y1inhom__simp := eval(y1inhom__simp, C1=0):

y1__full := C1*y1homA(Xi,tau1) + C2*y1homB(Xi,tau1)/(-8/(m-1)^2) +
        C3*y1homC(Xi,tau1) + y1inhom__simp
        :

y1__clean := C1*JacobiCN(u,k)*JacobiDN(u,k)*JacobiSN(u,k)
        +C2*(2*JacobiCN(u,k)*JacobiDN(u,k)*JacobiSN(u,k)*(m^2-m+1)*EllipticE(JacobiSN(u,k),k)+2*m*(m^2-m+1)*JacobiSN(u,k)^4+(-2*m^3+m^2+m-2)*JacobiSN(u,k)^2
                -JacobiCN(u,k)*JacobiDN(u,k)*u*(m-1)*(m-2)*JacobiSN(u,k)+m^2-2*m+1)
        +C3*JacobiSN(u,k)*
                (-2*JacobiSN(u,k)*(JacobiCN(u,k)^2)^(1/2)*(JacobiDN(u,k)^2)^(1/2)*JacobiCN(u,k)*JacobiDN(u,k)*m*(m^2-m+1)-2*JacobiCN(u,k)*JacobiDN(u,k)*(m-1)*(m^2-m+1)*EllipticF(JacobiSN(u,k),k)
                +3*m*JacobiCN(u,k)*JacobiDN(u,k)*(m+1)*EllipticE(JacobiSN(u,k),k)+2*m^2*(m^2-m+1)*JacobiSN(u,k)^5-m*(1+m)*(2-m)*(1-2*m)*JacobiSN(u,k)^3-m*(m+1)^2*JacobiSN(u,k)+u*(m-1)*JacobiCN(u,k)*
                JacobiDN(u,k)*(2*m^2+m+2))
        +
(
-6/135*Delta(tau1)*H(tau1)*m*Gtilde/C*(-2*(2*JacobiCN(u,k)*JacobiDN(u,k)*JacobiSN(u,k)*(m^2-m+1)*EllipticE(JacobiSN(u,k),k)+2*m*(m^2-m+1)*JacobiSN(u,k)^4-(1+m)*(2*m^2-3*m+2)*JacobiSN(u,k)^2
-JacobiCN(u,k)*JacobiDN(u,k)*u*(m-1)*(m-2)*JacobiSN(u,k)+(m-1)^2)*EllipticK(k)*m*(JacobiCN(u,k)^2)^(1/2)*(JacobiDN(u,k)^2)^(1/2)*((m-1)*(m-2)*EllipticK(k)-2*EllipticE(k)*(m^2-m+1))*JacobiSN(
u,k)-3*JacobiDN(u,k)*JacobiCN(u,k)*JacobiSN(u,k)*((m-1)^2*(2*m^4-4*m^3+11*m^2-6*m+4)*EllipticK(k)^2+2*(m-1)*(2*m^2-3*m+4)*(m^2-m+1)*EllipticE(k)*EllipticK(k)+4
*EllipticE(k)^2*(m^2-m+1)^2)*EllipticE(JacobiSN(u,k),k)^2+2*(2*(1-m)*JacobiDN(u,k)*EllipticK(k)*JacobiCN(u,k)*((m-1)*(m-2)*EllipticK(k)-2*EllipticE(k)*(m^2-m+1))*(m^2-m+1)*JacobiSN(u,k)*EllipticF(
JacobiSN(u,k),k)+2*EllipticK(k)*m^2*((m-1)*(m-2)*EllipticK(k)-2*EllipticE(k)*(m^2-m+1))*(m^2-m+1)*JacobiSN(u,k)^6-m*((6*m^6-22*m^5+57*m^4-92*m^3+83*m^2-48*m+16)*EllipticK(k)^2+2*(m-2)*(m^2-
m+1)*(4*m^2-7*m+7)*EllipticE(k)*EllipticK(k)+12*EllipticE(k)^2*(m^2-m+1)^2)*JacobiSN(u,k)^4+((29*m^2-32*m+6*m^7-21*m^6+47*m^5-56*m^4+15*m^3+12)*EllipticK(k)^2+2*(6*m^6-20*m^5+34*m^4-24*m^3-\
11*m^2+25*m-12)*EllipticE(k)*EllipticK(k)+6*EllipticE(k)^2*(2*m^2-3*m+2)*(m+1)*(m^2-m+1))*JacobiSN(u,k)^2+u*(m-1)*JacobiDN(u,k)*JacobiCN(u,k)*(m-2)*((3*m^4-7*m^3+11*m^2-11*m+4)*
EllipticK(k)^2+2*EllipticE(k)*(m^3-3*m^2+9*m-5)*EllipticK(k)+6*EllipticE(k)^2*(m^2-m+1))*JacobiSN(u,k)-3*(m-1)^2*((m^4-3*m^3+6*m^2-6*m+2)*EllipticK(k)^2+2*EllipticE(k)*(m^3-2*m^2+4*m-2)*
EllipticK(k)+2*EllipticE(k)^2*(m^2-m+1)))*EllipticE(JacobiSN(u,k),k)+2*(m-1)*EllipticK(k)*((m-1)*(m-2)*EllipticK(k)-2*EllipticE(k)*(m^2-m+1))*(-m*(2*m^2-2*m+2)*JacobiSN(u,k)^4+(2*m^3-m^2-m+2)
*JacobiSN(u,k)^2+JacobiCN(u,k)*JacobiDN(u,k)*u*(m-1)*(m-2)*JacobiSN(u,k)-(m-1)^2)*EllipticF(JacobiSN(u,k),k)-2*u*(m-1)*EllipticK(k)*m^2*((m^2-3*m+2)*EllipticK(k)-2*EllipticE(k)*(m^2-m+1))
*(m-2)*JacobiSN(u,k)^6+4*JacobiDN(u,k)*EllipticK(k)*m^2*JacobiCN(u,k)*((m-1)*(m-2)*EllipticK(k)-2*EllipticE(k)*(m^2-m+1))*(m^2-m+1)*JacobiSN(u,k)^5+6*u*(m-1)*((m^2+2)*(m-1)^2*EllipticK(k)^2
-2*(m-1)*(m-2)*EllipticE(k)*EllipticK(k)+2*EllipticE(k)^2*(m^2-m+1))*m*(m-2)*JacobiSN(u,k)^4-JacobiDN(u,k)*m*JacobiCN(u,k)*((6*m^6-20*m^5+49*m^4-84*m^3+87*m^2-58*m+20)*EllipticK(k)^2+
2*(2*m^3-13*m^2+23*m-16)*(m^2-m+1)*EllipticE(k)*EllipticK(k)+12*EllipticE(k)^2*(m^2-m+1)^2)*JacobiSN(u,k)^3-u*(m-1)*((6*m^6-23*m^5+30*m^4-13*m^3-20*m^2+36*m-16)*EllipticK(k)^2+2*(2*m^4-4*
m^3+3*m^2+11*m-10)*(m-2)*EllipticE(k)*EllipticK(k)+6*(2*m^4+m^3-5*m^2+4*m-4)*EllipticE(k)^2)*JacobiSN(u,k)^2-1/4*JacobiDN(u,k)*((m-1)*(3*(2*u^2-9)*m^5+(-40*u^2+49)*m^4+2*(51*u^2-20)*m^3+2*(-\
62*u^2+28)*m^2+2*(36*u^2-28)*m-16*u^2+36)*EllipticK(k)^2+2*(6*m^6+4*(u^2-4)*m^5+(-38*u^2+27)*m^4+(124*u^2-37)*m^3+2*(-91*u^2+42)*m^2+2*(62*u^2-35)*m-32*u^2+24)*EllipticE(k)*EllipticK(k)+6*(
7*(2*u^2+1)*m^4-9*(4*u^2+1)*m^3+2*(19*u^2-2)*m^2+2*(-12*u^2+5)*m+8*u^2-2)*EllipticE(k)^2)*JacobiCN(u,k)*JacobiSN(u,k)+u*(m-1)^2*((3*m^4-13*m^3+22*m^2-20*m+8)*EllipticK(k)^2+2*
EllipticE(k)*(m^3-8*m^2+14*m-10)*EllipticK(k)+6*(3*m^2-m+2)*EllipticE(k)^2))/(m-1)^2/m^3/(m*(m-1)*EllipticK(k)^2+2*EllipticE(k)*EllipticK(k)-2*EllipticE(k)^2)
):

# Replace u with Xi/Delta(tau1)
y1__clean := eval(y1__clean, u=Xi/Delta(tau1)):

y1__full - y1__clean:
expand(%):
CodeTools:-Test(%, 0, label="Check that the complete y1 solution is simplified correctly", quiet=true):

## Check that the complete y1 is the solution to L1eqn

y1 = unapply(y1__clean, (Xi,tau1)):
# Replace Xi with its function definitions
eval(%, {Xi = Xi(tau1)}):

# Insert into L1eqn
eval(L1eqn, %):

# Insert lower order solutions
eval(%, sols):
eval['recurse'](%, compat__sols):
# Simplify
expand(lhs(%)-rhs(%)):

eval(%, {A=8, Gtilde=3, B=5, C=7, H0=4, Xi = (x->9), tau1=2,
        C1=8, C2=12, C3=11, k=0.45}):
evalf(%):

# Check that it is accurate to within 1e-10
abs(% - 0) < 1e-10:
evalb(%):

CodeTools:-Test(%, true, label="Check that y1 is the solution L1 equation", quiet=true):
