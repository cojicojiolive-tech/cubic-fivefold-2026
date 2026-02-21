TOP-LEVEL README (Text)

Provenance
----------
This collection of scripts was used in the paper
"Boundary of the Moduli Space of Stable Cubic Fivefolds".

Author
------
Yasutaka Shibata

Code Overview
-------------
Under the folder `code`, there are four subfolders that mirror the section numbering of the paper:
  - Section2
  - Section5
  - Section6
  - Section7
  - Section8

Each subfolder corresponds to the paper section with the same number and includes its own dedicated README with detailed instructions.
This top-level README provides only a high-level overview.

Section Summaries
-----------------
• Section2
  - Purpose:
    Scripts that generate the list of maximal 1-PS candidates for strictly semistable cubic fivefolds
    (after discarding the unstable candidate that does not contain the barycenter).
  - Output:
    The final list consists of 22 maximal strictly semistable candidates used in the paper.
  - Software: SageMath.

• Section5
  - Purpose:
    Computations of singular loci of the closed-orbit normal forms
    (e.g., Jacobian ideals, saturation, eliminations).
  - Software: Macaulay2 and Singular.

• Section6
  - Purpose:
    Detailed mathematical proofs computing the global minimal exponents for all 21 boundary families, demonstrating that the value is exactly 7/3 in every case.
  - Output:
    A supplementary theoretical document containing the exhaustive case-by-case derivations (using the Holomorphic Splitting Lemma and Log Canonical Threshold computations).
  - Software: None (Analytical mathematical proofs).

• Section7
  - Purpose:
    Determination of adjacency relations (Kirwan wall-crossing / GIT adjacency) among the boundary strata.
  - Software: SageMath.

• Section8
  - Purpose:
    Implementation of the sieve ("filter") method used to rule out all nontrivial inclusions among the 21 boundary families.
    Concretely, this includes:
      (1) Apolar Betti-number filter,
      (2) Singular-locus Hilbert-function filter.
   - Software: Macaulay2.

Software Environment
--------------------
The following versions were used on a Mac Studio (Apple Silicon, arm64-Darwin).

• SageMath
  - Version: 10.7
  - Release Date: 2025-08-09

• Singular
  - Version: 4.4.1 (44102, 64 bit)
  - Platform: arm64-Darwin (macOS, Apple Silicon)
  - Build date: Jul 8 2025
  - Linked libraries:
    - GMP 6.3.0
    - NTL 11.5.1
    - FLINT 3.3.1

• Macaulay2
  - Version: 1.25.06
  - Platform: arm64-Darwin (macOS, Apple Silicon)

Notes
-----
- All versions listed above are those installed and used on the Mac Studio (Apple Silicon, arm64-Darwin).
- Using Singular and Macaulay2, the computations in Sections 5 and 8
  (e.g., saturated Jacobian ideals, apolar invariants, and the filter-based non-inclusion verification)
  were reproduced.
