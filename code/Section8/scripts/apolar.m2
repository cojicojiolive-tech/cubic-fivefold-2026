-- ============================================================
--  filter1_fixed_k1to21_log.m2
--
--  (Section 7) Filter 2 in the paper: Apolar Betti numbers
--  
--  Fix:
--    In normalForm(k), some cubics were written across multiple lines inside
--    a block ( ... ). In Macaulay2, a newline can terminate an expression
--    inside a block, so only the last line could be returned.
--    We wrap the *entire cubic* in parentheses for those cases.
--
--  Batch:
--    For k = 1..21, we build
--      f = (wt=0 closed-orbit normal form) + (random wt>0 part)
--    then compute:
--      I = Ann(f)  (apolar ideal)
--      betti res(S/I)
--      HilbertFunction[0..3] of S/I
--    and write everything to a log file.
-- ============================================================

needsPackage "InverseSystems";

S = QQ[x_0..x_6];

-- ------------------------------------------------------------
--  1-PS weight vectors r_k (Proposition 2.3)
-- ------------------------------------------------------------
rList = {
  { 8, 3, 2,-1,-2,-4,-6}, -- r1
  { 6, 4, 1,-1,-2,-3,-5}, -- r2
  { 4, 2, 1,-1,-1,-2,-3}, -- r3
  { 3, 2, 1, 0,-1,-2,-3}, -- r4
  { 4, 2, 1, 0,-1,-2,-4}, -- r5
  { 5, 3, 2, 1,-1,-4,-6}, -- r6
  { 6, 4, 2, 1,-2,-3,-8}, -- r7
  { 4, 1, 1, 0,-2,-2,-2}, -- r8
  { 2, 2, 0, 0,-1,-1,-2}, -- r9
  { 2, 1, 0, 0,-1,-1,-1}, -- r10
  { 2, 0, 0, 0, 0,-1,-1}, -- r11
  { 3, 2, 1, 1,-1,-2,-4}, -- r12
  { 2, 1, 1, 0,-1,-1,-2}, -- r13
  { 2, 2, 0,-1,-1,-1,-1}, -- r14
  { 2, 1, 1, 0, 0,-2,-2}, -- r15
  { 2, 1, 0, 0, 0,-1,-2}, -- r16
  { 1, 1, 1, 0, 0,-1,-2}, -- r17
  { 1, 1, 0, 0, 0,-1,-1}, -- r18
  { 2, 2, 2, 0,-1,-1,-4}, -- r19
  { 1, 1, 1, 1, 0,-2,-2}, -- r20
  { 1, 1, 0, 0, 0, 0,-2}, -- r21
  { 1, 0, 0, 0, 0, 0,-1}  -- r22 (not used in the k=1..21 batch below)
};

-- ------------------------------------------------------------
--  Degree-3 monomials and weights
-- ------------------------------------------------------------
allMons3 = flatten entries basis(3, S);

-- robust exponent vector extractor (Matrix or List behavior)
expVec = m -> (
  E := exponents m;
  if instance(E, Matrix) then flatten entries E else flatten E
);

monWeight = (r, m) -> (
  e := expVec m;
  if #e != 7 then error("bad exponent length = " | toString(#e) | " for monomial " | toString m);
  sum(0..6, i -> (r#i) * (e#i))
);

splitSupport = r -> (
  monsGe0 := select(allMons3, m -> monWeight(r,m) >= 0);
  monsEq0 := select(allMons3, m -> monWeight(r,m) == 0);
  monsGt0 := select(allMons3, m -> monWeight(r,m) > 0);
  {monsGe0, monsEq0, monsGt0}
);

supportCache = apply(rList, r -> splitSupport r);
-- supportCache#(k-1) = {monsGe0, monsEq0, monsGt0}

-- ------------------------------------------------------------
--  Random nonzero integer coefficient in [-B,B]
-- ------------------------------------------------------------
randNZ = B -> (
  if B < 1 then error "randNZ: need B>=1";
  a := random(2*B+1) - B;
  while a == 0 do a = random(2*B+1) - B;
  a
);

-- ------------------------------------------------------------
--  Pentahedron-type cubic (for k=11 and k=21/22), parameters fixed
-- ------------------------------------------------------------
pentahedronCubic = (v1,v2,v3,v4) -> (
  cs := {1,2,3,5,7};
  Ls := {v1, v2, v3, v4, v1 + 2*v2 + 3*v3 + 5*v4};
  sum(0..4, i -> (cs#i) * (Ls#i)^3)
);

-- ------------------------------------------------------------
--  Closed-orbit normal forms (Table 2), parameters fixed safely
-- ------------------------------------------------------------
normalForm = k -> (
  if k == 1 then
    x_2*x_3^2 + x_1*x_3*x_4 + x_2^2*x_5 + x_0*x_5^2 + x_1^2*x_6 + x_0*x_4*x_6

  else if k == 2 then
    x_2^2*x_4 + x_1*x_4^2 + x_1*x_3*x_5 + x_0*x_5^2 + x_1*x_2*x_6 + x_0*x_3*x_6

  else if k == 3 then
    x_1*x_3^2 + x_1*x_3*x_4 + x_1*x_4^2 + x_2^2*x_5 + x_0*x_5^2 + x_1*x_2*x_6 + x_0*x_3*x_6 + x_0*x_4*x_6

  else if k == 4 then (
    alpha := 1; beta := 2;
    x_3^3 + x_2*x_3*x_4 + x_1*x_4^2 + x_2^2*x_5 + x_1*x_3*x_5 + x_0*x_4*x_5 + alpha*x_1*x_2*x_6 + beta*x_0*x_3*x_6
  )

  else if k == 5 then (
    alpha := 1; beta := 2;
    x_3^3 + x_2*x_3*x_4 + x_1*x_4^2 + x_2^2*x_5 + x_1*x_3*x_5 + x_0*x_5^2 + alpha*x_1^2*x_6 + beta*x_0*x_3*x_6
  )

  else if k == 6 then
    x_2*x_4^2 + x_2^2*x_5 + x_1*x_3*x_5 + x_0*x_4*x_5 + x_1^2*x_6 + x_0*x_3*x_6

  else if k == 7 then
    x_3^2*x_4 + x_1*x_4^2 + x_2*x_3*x_5 + x_0*x_5^2 + x_1^2*x_6 + x_0*x_2*x_6

  else if k == 8 then (
    rho := 2; sigma := 3;
    x_3^3 + x_0*x_4^2 + x_0*x_5^2 + x_0*x_6^2 + x_1^2*x_4 + rho*x_1*x_2*x_5 + sigma*x_2^2*x_6
  )

  else if k == 9 then (
    tau := 3; rho := 2;
    x_2^2*x_3 + tau*x_2*x_3^2 + x_0*x_4^2 + rho*x_0*x_5^2 + x_1*x_4^2 + x_1*x_5^2 + x_0*x_2*x_6 + x_1*x_3*x_6
  )

  else if k == 10 then (
    tau := 3; rho := 2;
    x_2^3 + tau*x_2^2*x_3 + rho*x_2*x_3^2 + x_3^3 + x_1*x_2*x_5 + x_1*x_3*x_4 + x_0*x_4*x_5 + x_0*x_6^2
  )

  else if k == 11 then
    pentahedronCubic(x_1,x_2,x_3,x_4) + x_0*(x_5^2 + x_6^2)

  else if k == 12 then
    x_1*x_4^2 + x_2^2*x_5 + x_3^2*x_5 + x_0*x_4*x_5 + x_1^2*x_6 + x_0*x_2*x_6

  else if k == 13 then (
    rho := 2; sigma := 3;
    x_3^3 + x_0*x_4^2 + x_0*x_5^2 + x_1*x_3*x_4 + rho*x_2*x_3*x_5 + x_1^2*x_6 + sigma*x_2^2*x_6 + x_0*x_3*x_6
  )

  -- IMPORTANT FIX: wrap the whole polynomial in ( ... ) so line breaks
  -- do not truncate the returned value.
  else if k == 14 then (
    tau := 3; -- safe: tau ∈ C× and tau ≠ ±1, 2
    (
      x_2^3 +
      x_0*(x_3^2 + x_4^2 + x_5^2 + x_6^2) +
      x_1*(x_3^2 + tau*x_4^2 - x_5^2 + 2*x_6^2)
    )
  )

  else if k == 15 then (
    tau := 3; rho := 2;
    x_3^2*x_4 + tau*x_3*x_4^2 + x_0*x_3*x_5 + x_0*x_4*x_6 + x_1^2*x_5 + rho*x_2^2*x_6
  )

  else if k == 16 then (
    sigma := 2; rho := 3; kappa := 5; nu := 7; mu := 11; lambda := 13;
    (
      x_2^3 + x_3^3 + sigma*x_4^3 + rho*x_2*x_3*x_4 +
      x_1*x_2*x_5 + x_0*x_3*x_6 + x_0*x_5^2 + x_1^2*x_6 +
      kappa*x_2^2*x_3 + nu*x_2*x_3^2 + mu*x_3^2*x_4 + lambda*x_2^2*x_4
    )
  )

  else if k == 17 then (
    tau := 3; rho := 2;
    x_3^2*x_4 + tau*x_3*x_4^2 + x_0*x_3*x_5 + x_1*x_4*x_5 + x_0^2*x_6 + x_1^2*x_6 + rho*x_2^2*x_6
  )

  else if k == 18 then (
    sigma1 := 2; sigma2 := 3; rho := 5; alpha := 7; beta := 11; gamma := 13;
    (
      x_2^3 + sigma1*x_3^3 + sigma2*x_4^3 + rho*x_2*x_3*x_4 +
      x_0*x_2*x_5 + x_1*x_3*x_5 + alpha*x_0*x_4*x_5 +
      x_0*x_2*x_6 + beta*x_1*x_3*x_6 + gamma*x_1*x_4*x_6
    )
  )

  else if k == 19 then (
    rho := 2; sigma := 3;
    (
      x_3^3 + (x_0*x_4^2 + x_1*x_4*x_5 + x_2*x_5^2) +
      x_6*(x_0^2 + x_2^2 + rho*x_1^2 + sigma*x_0*x_2)
    )
  )

  else if k == 20 then (
    tau := 3; -- safe: tau ∈ C× and tau ≠ ±1, 2
    (
      x_4^3 +
      x_5*(x_0^2 + x_1^2 + x_2^2 + x_3^2) +
      x_6*(x_0^2 + tau*x_1^2 - x_2^2 + 2*x_3^2)
    )
  )

  else if k == 21 then
    pentahedronCubic(x_2,x_3,x_4,x_5) + x_6*(x_0^2 + x_1^2)

  else if k == 22 then (
    -- Not used in the default k=1..21 batch.
    pentahedronCubic(x_2,x_3,x_4,x_5) + x_0*x_1*x_6
  )

  else error "normalForm: k must be in 1..22"
);

-- ------------------------------------------------------------
--  Build f_k = (normal form in wt=0) + (random wt>0 part)
-- ------------------------------------------------------------
randomFkFixedNF = (k, B) -> (
  if k < 1 or k > #rList then error("k must be in 1.." | toString(#rList));
  r := rList#(k-1);

  f0 := normalForm(k);

  -- sanity check: f0 should be wt=0 under r_k
  monsF0 := flatten entries monomials f0;
  bad := select(monsF0, m -> monWeight(r,m) != 0);
  if #bad > 0 then (
    print("WARNING: normal form for k=" | toString(k) | " has nonzero-weight monomials:");
    scan(bad, m -> print(toString(m) | "  weight=" | toString(monWeight(r,m))));
  );

  monsp := supportCache#(k-1)#2; -- wt>0 monomials
  coeffsP := apply(#monsp, i -> randNZ(B));
  p := sum(#monsp, i -> (coeffsP#i) * (monsp#i));

  f0 + p
);

-- ------------------------------------------------------------
--  Compute apolar data for one f
-- ------------------------------------------------------------
apolarData = (f, hfMax) -> (
  I := trim inverseSystem(f, DividedPowers => false);
  M := coker gens I;                 -- S/I as an S-module
  BT := betti res M;                 -- Betti table
  HF := for d from 0 to hfMax list hilbertFunction(d, S/I);
  degA := degree(S/I);
  {I, BT, HF, degA}
);

-- ------------------------------------------------------------
--  Batch run: k=1..21, write a single log file
-- ------------------------------------------------------------
seedBase = 20260214;
coeffBound = 9;      -- random coefficient bound (>=1)
hfMax = 3;           -- apolar algebra has socle degree 3
kMin = 1;
kMax = 21;

logPath = "filter1_apolar_k1to21.log";
out = openOut logPath;

out << "# Filter1 (Apolar Betti numbers) batch log" << endl;
out << "# seedBase=" << toString(seedBase) << ", coeffBound=" << toString(coeffBound) << ", k=" << toString(kMin) << ".." << toString(kMax) << endl;
out << endl;

for k from kMin to kMax do (
  out << "============================================================" << endl;
  out << "k = " << toString(k) << endl;

  setRandomSeed(seedBase + k);

  r := rList#(k-1);
  out << "r_k = " << toString(r) << endl;

  f := randomFkFixedNF(k, coeffBound);
  out << "f = " << toString(f) << endl;

  -- quick support stats (ambient degree-3 monomials)
  out << "#(wt=0 mons in degree 3) = " << toString(#supportCache#(k-1)#1) << endl;
  out << "#(wt>0 mons in degree 3) = " << toString(#supportCache#(k-1)#2) << endl;

  data := apolarData(f, hfMax);
  I := data#0;
  BT := data#1;
  HF := data#2;
  degA := data#3;

  out << "Apolar ideal I = Ann(f):" << endl;
  out << "  numgens(I) = " << toString(numgens I) << endl;
  out << "  degrees gens(I) = " << toString(degrees gens I) << endl;

  out << "Betti table of S/I:" << endl;
  out << net BT << endl;

  out << "HilbertFunction[0.." << toString(hfMax) << "] of S/I = " << toString(HF) << endl;
  out << "degree(S/I) (length) = " << toString(degA) << endl;
  out << endl;
);

close out;
print("Wrote log to: " | logPath);
