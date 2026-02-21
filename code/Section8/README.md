# Apolar Betti & Hilbert-Function Filter for Strictly Semistable Cubic Fivefolds

This repository is a small **Macaulay2** companion to

**Yasutaka Shibata**, *The boundary of the moduli space of stable cubic fivefolds*  
arXiv:1401.4525 — https://arxiv.org/abs/1401.4525

It reproduces the computation used in **Section 8** “Non-inclusions and Filters”, specifically
**§8.2 (Filter 2: Apolar Betti numbers)**, where generic **apolar Betti tables** (and the common
Hilbert function) are computed for the 21 boundary families \(\Phi_k\) of strictly semistable cubic
fivefolds.

## What this script does (paper correspondence)

In §8.2 the *apolar ideal* and *apolar algebra* of a cubic form \(f\) are used:

- \(S = \mathbb{C}[x_0,\dots,x_6]\)
- \(R = \mathbb{C}[\partial_0,\dots,\partial_6]\), acting on \(S\) by differentiation
- \(\mathrm{Ann}(f) = \{D \in R \mid D\cdot f = 0\}\)
- \(A_f = R/\mathrm{Ann}(f)\) (graded Artinian Gorenstein)

**Filter 2 (Apolar Betti filter)** relies on:

- **Upper semicontinuity of graded Betti numbers** in flat families (Lemma 8.2).
- The comparison is performed **within a fixed Hilbert-function stratum**.
  In the paper (and in this script’s default run), the generic apolar algebras satisfy
  \(HF(A_f)=(1,7,7,1)\).

The script `apolar.m2` computes, for each of the 21 boundary families \(\Phi_k\) (\(k=1,\dots,21\)):

1. A “numerically generic” cubic \(f \in \Phi_k\) by
   - taking the **weight–0 closed-orbit normal form** (Table 2), and
   - adding a random linear combination of **positive-weight degree-3 monomials**
     (exactly as described in §8.2).
2. The **apolar ideal** \(I=\mathrm{Ann}(f)\) (via the Macaulay2 package `InverseSystems`).
3. The **graded Betti table** of \(S/I\) (equivalently \(R/\mathrm{Ann}(f)\) up to renaming variables).
4. The **Hilbert function** `HilbertFunction[0..3]` of \(S/I\), to explicitly verify that we are in
   the intended Hilbert-function stratum before comparing Betti tables across families.

> **Note on naming:** the script/log filenames contain `filter1`, but **this computation corresponds to
> Filter 2 (§8.2)** in the paper (Apolar Betti numbers).

## Repository contents

- `apolar.m2`  
  Main Macaulay2 script (batch run for \(k=1..21\)).

- `filter1_apolar_k1to21.log`  
  Example output produced by `apolar.m2` with the default random seed and parameters.

- `cubicfivefold.pdf`  
  Local copy of the paper PDF.

## Requirements

- **Macaulay2**
- Macaulay2 package: **InverseSystems**  
  (`apolar.m2` starts with `needsPackage "InverseSystems";`)

The script runs over `QQ` (`S = QQ[x_0..x_6]`). The Betti tables / Hilbert functions used for the filter
are invariant under base-field extension in this setting, so this is compatible with the paper’s complex
setup.

## Quick start

From the repository root:

```bash
M2 -q < apolar.m2
