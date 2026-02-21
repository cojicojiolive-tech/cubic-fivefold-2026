Section 5 — Singular Locus Analysis (Scripts)

This folder contains the scripts used to analyze the singular loci of the 21 closed-orbit normal forms in Section 5 of the paper. 
The computations use Macaulay2 (for Jacobian ideals, saturation, and set-theoretic primary decomposition). 


Folder Structure:
script/
  k1/
    components/
      components.m2
   
  k2/
    components/
      components.m2
  ...
  k6/
    components/
      components.m2
 
  ...
  k21/
    components/
      components.m2

There are 21 case folders, k1 … k21, corresponding to the normal forms φ_k^nf from Section 4.
Each case has a "components/" subfolder with components.m2.

Prerequisites:
- Macaulay2 (https://macaulay2.com)

Make sure both executables are available on your PATH.

Instructions:

A. Compute the set-theoretic singular locus (all k)
--------------------------------------------------
For any case kX (e.g., k1, k7, …):
  cd script/kX/components
  M2 --script components.m2
This computes the saturated Jacobian ideal J(φ_k^nf) and decomposes the set-theoretic singular locus Sing(X_k).
The output reproduces the positive-dimensional singular locus given in Table 3 of the paper.

