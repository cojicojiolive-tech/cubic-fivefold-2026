Cd ----------------------------------------
-- 0. Ring and polynomial
----------------------------------------
R = QQ[x0,x1,x2,x3,x4,x5,x6];

L0 = x1+x2+x3+x4;
L1 = x1;
L2 = x2;
L3 = x3;
L4 = x4;

c0=1;
c1=2;
c2=3;
c3=4;
c4=5;

F = (c0*L0^3+c1*L1^3+c2*L2^3+c3*L3^3+c4*L4^3+x0*(x5^2+x6^2)); 

m = ideal vars R;


----------------------------------------
-- 2. Projective singular-locus ideal (via J only)
----------------------------------------
J       = ideal jacobian matrix {{F}};         -- gradient ideal
IprojJ  = saturate(J, m);                      -- projectivized singular locus in P^6


minsJ  = minimalPrimes IprojJ;

print netList minsJ; 




scan(minsJ, P -> (
  print concatenate(
    "codim=", toString codim P,
    ", degree=", toString degree P,
    ", ideal=", toString P
  )
));