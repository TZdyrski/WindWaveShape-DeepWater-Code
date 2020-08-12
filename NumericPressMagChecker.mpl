#!/home/tzdyrski/bin/maple -q

### Deep water
print(`Deep Water`):

print(`Section 2.4 calculations`):
epsilon := 0.1; # ak
lambda := 2; # meters

rhoAonrhoW := 1.225*10^(-3):
psiP := 3*Pi/4:

#P := 1;
P := epsilon^2;

k := 2*Pi/lambda:
a := epsilon/k:
H := 2*a;

g := 9.8: # meter per second^2
vonKarman := 0.4: # von Karman constant

gammaOnF := 2*Pi*P*sin(psiP):
gamma/f = evalf(gammaOnF);

uStarOnC0 := sqrt(gammaOnF/2/Pi/32.5/rhoAonrhoW):
'u_star'/c_0 = evalf(%);

z0 := H*1200*(H/lambda)^4.5;

U_10 = 'u_star'*ln(10/z0)/vonKarman;

U10OnC0 := uStarOnC0*ln(10/z0)/vonKarman:
U_10/c_0 = evalf(%);

C0 := sqrt(g/k):

U10 := U10OnC0*C0:
U_10 = evalf(%);

restart:

print(`Section 5.3 calculations`):
epsilon := 0.15; # ak
kh := 2.5:

rhoAonrhoW := 1.225*10^(-3):
psiP := 3*Pi/4:

uStarOnC0 := 0.5;
#uStarOnC0 := 1.5;

P := 32.5*rhoAonrhoW/sin(psiP)*uStarOnC0^2:
'P' = evalf(P);
'P' = 'epsilon'^(evalf(ln(P)/ln(epsilon)));

### Shallow water
restart:

print(`Shallow Water`):

print(`Sample Field Data`):
epsilon := 0.1; # a/h
mu := epsilon; # (kh)^2

rhoAonrhoW := 1.225*10^(-3):
psiP := Pi/2:

'rhoAonrhoW*csc(psiP)' = evalf(rhoAonrhoW*csc(psiP));

h := 10; # depth in meters

z := 10: # wind speed measurement height in meters

kh := sqrt(mu): # kh
k := kh/h: # wavenumber in meters^(-1)
lambda := 2*Pi/k: # wavelength in meters

a := epsilon*h: # amplitude in meters
ak := epsilon*sqrt(mu): # ak
H := 2*a: # wave height in meters

g := 9.8: # acceleration due to gravity in meter per second^2
c0 := sqrt(g/k*tanh(kh)): # unforced phase speed

# Calculate uLambdaOn2 and y separately
z0 := H*1200*(H/lambda)^(4.5): # roughness length in meters
uLambdaOn2 := Uonz*ln(lambda/2/z0)/ln(z/z0): # wind speed measured at z=lambda/2
y := ak*(uLambdaOn2/c0-1)^2:

# Calculate y all at once
y := ak*(Uonz/c0*(ln(2400)+5.5*ln(epsilon*sqrt(mu)/Pi))/(ln(1200)+4.5*ln(epsilon*sqrt(mu)/Pi)+ln(H/z))-1)^2:
'y' = evalf(%);

b := 4.91:
q := 3.98:

solve(y-1=0,Uonz):
op(select(x -> type(x,positive),{%})):
print(cat(`For U_`,z,`<`,%,`:`)):

P := rhoAonrhoW*csc(psiP)*y*(b-q*G):
eval(%,G=0):
eval(%, Uonz=1/UonzInv):
convert(MultiSeries:-series(%,UonzInv=0,1),polynom):
eval(%, UonzInv=1/Uonz):
'P' = evalf(%);

Uonz := 50: # U_z wind speed in meter per second
cat(`U_`,z) = Uonz;
y := eval(y, 'Uonz'=Uonz):

G := Heaviside(y-1):

P := rhoAonrhoW*csc(psiP)*y*(b-q*G):
'P' = evalf(%);
'P' = 'epsilon'^(evalf(ln(P)/ln(epsilon)));

restart:

print(`Feddersen & Veron Values`):
# Location I values
kh := 1.2:
epsilon := 0.14: # a/h
h := 0.37: # depth in meters

# Location II values
#kh := 0.85:
#epsilon := 0.25: # a/h
#h := 0.23: # depth in meters

rhoAonrhoW := 1.225*10^(-3):
psiP := Pi/2:

'rhoAonrhoW*csc(psiP)' = evalf(rhoAonrhoW*csc(psiP));


z := 0.3: # wind speed measurement height in meters

k := kh/h: # wavenumber in meters^(-1)
lambda := 2*Pi/k: # wavelength in meters
mu := kh^2:

a := epsilon*h: # amplitude in meters
ak := epsilon*sqrt(mu): # ak
H := 2*a: # wave height in meters

g := 9.8: # acceleration due to gravity in meter per second^2
c0 := sqrt(g/k*tanh(kh)): # unforced phase speed

# Calculate uLambdaOn2 and y separately
z0 := H*1200*(H/lambda)^(4.5): # roughness length in meters
uLambdaOn2 := Uonz*ln(lambda/2/z0)/ln(z/z0): # wind speed measured at z=lambda/2
y := ak*(uLambdaOn2/c0-1)^2:

# Calculate y all at once
y := ak*(Uonz/c0*(ln(2400)+5.5*ln(epsilon*sqrt(mu)/Pi))/(ln(1200)+4.5*ln(epsilon*sqrt(mu)/Pi)+ln(H/z))-1)^2:
'y' = evalf(%);

b := 4.91:
q := 3.98:

solve(y-1=0,Uonz):
op(select(x -> type(x,positive),{%})):
print(cat(`For U_`,z,`>`,%,`:`)):

P := rhoAonrhoW*csc(psiP)*y*G:
eval(%, G=b-q):
eval(%, Uonz=1/UonzInv):
convert(MultiSeries:-series(%,UonzInv=0,1),polynom):
eval(%, UonzInv=1/Uonz):
'P' = evalf(%);

Uonz := 8: # U_z wind speed in meter per second
cat(`U_`,z) = Uonz;
y := eval(y, 'Uonz'=Uonz):

G := b-q*Heaviside(y-1):

P := rhoAonrhoW*csc(psiP)*y*G:
'P' = evalf(%);
'P' = 'epsilon'^(evalf(ln(P)/ln(epsilon)));
