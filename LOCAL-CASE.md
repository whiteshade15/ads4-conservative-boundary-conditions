# The local case has a much shorter proof

If S is assumed to be *the set of all fields satisfying* a family of homogeneous linear boundary conditions of finite order (locality), then invariance and (H2) are enough, and no energy is needed. For Maxwell fields this argument is not ours: it was given in a maintainer's comment by "Schuture" on [physics-commons #15280](https://github.com/OpenRSI-Foundation/physics-commons/issues/15280) (page read 2026-12-31; comment posted by 2026-12-30 19:17 UTC, before this work), which cites F. A. Dolan, hep-th/0508031, eq. (3.42), for the irreducibility used below [S: Dolan not read by us; the Casimir argument replaces it]. We restate it, and note that it applies word for word to linearized gravity.

Let s = 1 or 2. The field equations express every derivative of K at the boundary through tangential derivatives of calE and calB, which are divergence-free (and, for s = 2, symmetric and trace-free) tensors of spin s and scaling dimension s+1 on the boundary. They transform in the same way under so(3,2). At a boundary point p, let R_p be the finite-order linear relations satisfied by all of S. By invariance of S, R_p is an invariant subspace of `D x R^2`, where D is the module of derivatives at p of one such current.

D is irreducible. A proper invariant subspace would contain a lowest-order element, of derivative order n >= 1 and spin j, annihilated by the special conformal generators. Equality of the quadratic Casimir values gives `(s+1+n)(s-2+n) + j(j+1) = (s+1)(s-2) + s(s+1)`:
- s = 1: `(n+2)(n-1) + j(j+1) = 0`, so n = 1, j = 0;
- s = 2: `n(n+3) + j(j+1) = 6`, so n = 1, j = 1.
In both cases this component occurs once and is the divergence, which is zero in D.

D is a lowest-weight module, so over C its only endomorphisms are scalars. Hence every submodule of `D ⊗ C^2` is `D ⊗ U'`. R_p is real, so U' is the complexification of a real subspace U of R^2, and `R_p = D x U`. No nonzero relation holds for all fields: by the same statement it would be `a calE + b' calB = 0`, which some field violates. U is the same at every p since the isometry group is transitive on the boundary.
- U = R^2: calE = calB = 0, so Phi = Phi_x = 0 at x = b for all t. Equation (1.1), a wave equation that can be solved in the x direction, gives Phi = 0. This contradicts (H2).
- U = 0: S contains all fields, in particular solutions in two different families S_[a:b'] with the same data vanishing near b (their existence is stated by Wald and Wang [C]). This contradicts uniqueness in (H2).
- dim U = 1: S = S_[a:b'].

**Consequence.** For local conditions, which is how Wald and Wang state their conjectures, PROOF.md is not needed. The argument above even covers every closed invariant S satisfying (H2) that obeys at least one nontrivial finite-order linear relation at one boundary point (when dim U = 1, S is contained in S_[a:b'], and step 4d of PROOF.md gives equality). What PROOF.md adds is the remaining case, where S obeys no such relation and has an energy satisfying (H3). Examples of conditions of this kind, before invariance is imposed, are the Ishibashi-Wald prescriptions with a different choice for each harmonic.

Irreducibility is also checked by brute force at derivative orders 1 to 5 in `review/verma.py`. This page was reviewed by the same separate AI agent as PROOF.md, not by a human expert.
