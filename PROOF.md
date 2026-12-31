# Conservative AdS-invariant boundary conditions for Maxwell fields and linearized gravity in AdS4: the one-parameter family is complete

Cyrus White (whiteshade15). Version of 2026-12-31. Status tags: [P] proved here, [C] cited and read, [S] assumed or read only in abstract.

## 0. Setting

Conformal metric of (the universal cover of) AdS4: `g = -dt^2 + dx^2 + sin^2 x dOmega^2`, `0 <= x <= b := pi/2`, physical metric `g/cos^2 x`. Write `y = sin x`, `c = cos x`, `Omega = cos x`, `n = d/dx`. The time slice is the closed half three-sphere H (a ball), its boundary is `x = b`.

Spin `s = 1`: `K_ab = F_ab`, a real source-free Maxwell field. Spin `s = 2`: `K_abcd = Omega C_abcd`, with `C_abcd` the linearized Weyl tensor (all indices down, physical metric) of a real solution of the linearized vacuum Einstein equation. It is gauge invariant. In both cases "field" means a solution with K smooth on `R x H`, boundary included.
On a slice, `E_i = K_{i t}`, resp. `E_ij = K_{i t j t}`, and B is the same expression in `*K`. E and B are (for s = 2 symmetric, trace-free) divergence-free, and `Z = E + iB` satisfies `dZ/dt = -i curl Z` up to an orientation sign.
Boundary tensors: `calE = K(.,n)`, resp. `K(.,n,.,n)`, restricted to directions tangent to the boundary, t included; `calB` the same for `*K`.

For real `(a,b') != (0,0)` let `S_[a:b']` be the space of all fields with `a calE + b' calB = 0` at the boundary.

**Hypotheses on a real vector space S of fields.**
- (H1) S is closed in the C-infinity topology of `R x H` and invariant under the connected isometry group of AdS (hence under Lie derivatives along Killing fields and under averages over rotations). *Any* set of homogeneous linear boundary conditions on K and finitely many derivatives, invariant as a set, gives such an S. Locality is not used otherwise.
- (H2) Every smooth datum (E,B) satisfying the constraints and vanishing near `x = b` is the datum at t = 0 of a unique element of S. Elements of S are determined by their data.
- (H3) There is a positive definite quadratic form Q on S, constant along time translation, with polarized form `Q(u,v) = B(u,v)` whenever the datum of u vanishes near `x = b`. Here B is the bulk energy. Also (closability): if `u_n` in S is Q-Cauchy and its data tend to those of `u` in S smoothly on compact subsets of the interior, then `Q(u_n - u) -> 0`.

Bulk energy: for s = 1, `1/2 int (|E|^2+|B|^2)`. For s = 2, the canonical energy. By Wald-Wang (arXiv 2609.10805v3, eq. (220)) [C] it is, on each harmonic (l,m), a positive multiple of the sum of the energies (1.4) of the two master fields. Only this is used: on each (l,m) the bulk energy is `1/2 int [<Phi_t,Phi_t>_W + <Phi_x,Phi_x>_W + (l(l+1)/y^2)<Phi,Phi>_W] dx` for some positive definite 2x2 matrix `W = W_l`.

**Theorem.** Let s = 1 or 2 and let S satisfy (H1)-(H3). Then `S = S_[a:b']` for exactly one `[a:b']` in the real projective line.

This contains the completeness conjectured by Wald and Wang (sections III.B and III.D), with "conservative" made precise by (H3). For local conditions, which is how they state it, LOCAL-CASE.md gives a much shorter proof without (H3); the point of the present text is that locality is not assumed. Conversely each `S_[a:b']` is invariant (its condition is covariant) and has well-posed dynamics [C: Wald-Wang, III.B, III.D]. It satisfies (H3) with Q = B: the boundary term `<Phi_t,Phi_x>_W` vanishes when W is a multiple of the identity (s = 1 by (1.4); s = 2 by (220) with the duality normalization (85) of Wald-Wang), B is positive definite, and it is closable since an L^2-type limit agrees with the local limit. It is closed. Solutions are determined by their data because B is conserved and positive definite, so (H1) and (H2) hold as well.

## 1. Reduction to master fields [P]

Let `L = l(l+1)`. Expand `Z_{r..r}` (all s indices along d/dx) as `sum Phi_lm(t,x) y^{-(s+1)} Y_lm`, `Phi = Phi_S + i Phi_V`, i.e. the real pair `Phi=(Phi_S,Phi_V)` gives the radial parts of E and B. Since `(x^i..x^j Z_{i..j})` is smooth at the centre its l-component is `O(y^l)`, so `Phi = O(y^{l+1})`. For the mixed components (one tangential index, orthonormal frame) write `Z_A = p D_A Y + q eps_A^B D_B Y`.
- Divergence: `(y^{s+1} Z_{r..r})_x / y^{s+1} + (1/y) D^A Z_A = 0` gives `p = Phi_x/(y^s L)`.
- Radial curl: `(curl Z)_{r..r} = ± q L Y / y`, so `q = ± i Phi_t/(y^s L)`.
- Curl, component (A,r..): `± eps_A^B [ (1/y) D_B Z_{r..r} - s cot x Z_B - (Z_B)_x ]`, which gives

  (1.1) `Phi_tt = Phi_xx - (L/y^2) Phi`.

For `l < s` the behaviour `Phi = O(y^{l+1})` makes `Z_{r..r}` singular unless Phi = 0. (l = 0, s = 1: Gauss law gives constant flux, hence 0. l = 0, s = 2: the divergence gives `Phi_x = 0`, and `Phi = O(y)`, so Phi = 0. l = 1, s = 2: there are no trace-free tangential tensors with l = 1, so `Z_AB = -(1/2) Z_rr g_AB`, and component A of the divergence reads `q_x + 3 cot x q = 0`, `p_x + 3 cot x p = Phi/(2 y^4)`. Boundedness gives q = 0, so Phi is static, `Phi = k y^2 (1+O(y^2))`, `p = Phi_x/(2y^2) ~ k/y`, and the second equation reads `2k/y^2 = k/(2y^2)`, so k = 0.) So only `l >= s` occur, and Phi determines K (for s = 2 the tangential part `Z_AB` follows from the divergence equation, component A, and its curl counterpart). All these expressions are local in x, and regularity at the centre corresponds as follows. Call Phi regular if `Phi = y^{l+1} h(y^2)` with h smooth. If Z is smooth, Phi is regular. Conversely, H is conformal to a flat ball and the constraints are conformally covariant. In flat space, for each l >= s and k >= 0 there is exactly one homogeneous polynomial solution of the constraints with radial part `r^{2k} P_l`, and one with zero radial part and mixed part `r^{2k} (x × grad) P_l` (count components: trace-free symmetric tensors minus the divergence, which is onto on polynomials; checked up to degree 6 in `review/smooth.py`). So all Taylor coefficients of Z at the centre are polynomial, and Z is smooth. Hence the data (Phi,Phi_t) of degree l that are regular and vanish near b correspond exactly to the smooth constrained data (E,B) of degree l that vanish near b.

Regular frequency solutions: for complex w let `R_{w,l}` be the solution of `R'' = (L/y^2 - w^2) R` with `R = y^{l+1}(1 + ...)`. It is even in w, real for real w.  Note `R_{l+1,l} = y^{l+1}`.

(1.2) Boundary tensors. At `x = b` one has `y = 1`, `cot x = 0`. The components of calE are: `E_{r..r}`; `Z`-mixed components of B rotated by eps; and for s = 2 the tangential tensor part of E (rotated), whose even coefficient is, by the divergence equation, a combination of `p_x` and `E_rr`, thus of `Phi_S` and `Phi_S,tt`, and whose odd coefficient is a multiple of `q_x`, i.e. of `(Phi_V)_{tx}`. Hence `calE = 0` iff for all l,m: `Phi_S = 0` and `(Phi_V)_x = 0` at b. By duality rotation, `a calE + b' calB = 0` iff at b

  (1.3) `a Phi_S + b' Phi_V = 0`,  `(-b' Phi_S + a Phi_V)_x = 0`.

(1.4) Energy for s = 1: from the formulas above `1/2 int |E|^2+|B|^2 = (1/2L) int [|Phi_t|^2+|Phi_x|^2+(L/y^2)|Phi|^2] dx`, so `W = I/L`.

## 2. Action of a boost [P]

`xi = e^{-it}( y cos(th) d_t + i grad(y cos th) )` is a complex combination of two boost Killing fields of AdS. Let `u = cos th`, and let a mode be `Phi = e^{-iwt} R_{w,l}(x) v`, v in C^2, times `Y_lm`. With `u Y_lm = A Y_{l+1,m} + B Y_{l-1,m}`, `A != 0`:

(2.1) Lie_xi (mode) = sum of modes of frequency `w+1`, same m, with

- degree l+1: vector `-i A ((l+1+s)/(l+1)) ((w+l+1)(w+l+2)/(2l+3)) v`;
- degree l: vector `± i (s m (w+l+1)/L) J v`, `J(v1,v2) = (v2,-v1)`;
- degree l-1: vector `i B ((l-s)/l)(2l+1) v`.

*Derivation.* `Lie_xi` on the all-radial component, for either self-dual part, multiplied by `y^{s+1}`: 
`i uY [c R' - w y R - (s+1) R/y] + i (Du.DY)[R/y - (s/L)(cR' - w y R)] ± h (s m/L)(y R' + w c R) Y`, h = ±1 the helicity. Terms: transport `y u d_t + i grad(yu).grad`; rotation of the radial frame `-s i cot x D^A u Z_A`; `-(s+1) i y u` from `d_t xi^t`, `nabla xi` and, for s = 2, the weight Omega; and `d_t xi^j`, which couples to the other field. Then use `Du.DY_l = -l A Y_{l+1} + (l+1) B Y_{l-1}`. The brackets become `((l+1+s)/(l+1))[cR'-wyR-(l+1)R/y]` and `((l-s)/l)[cR'-wyR+lR/y]`. Lie_xi maps fields to fields, so each bracket is a multiple of `R_{w+1,l+1}`, `R_{w+1,l-1}`, `R_{w+1,l}`; the constants are the leading coefficients at y = 0, using `R = y^{l+1}(1 + ((l+1)^2-w^2)/(4l+6) y^2+...)`. In particular

(2.2) `y R'_{w,l} + w c R_{w,l} = (w+l+1) R_{w+1,l}`, and replacing w by -w, `y R'_{w,l} - w c R_{w,l} = (l+1-w) R_{w-1,l}`.

These radial identities are checked symbolically for indeterminate (l,w) in `scripts/identites.py`. Formula (2.1) is checked on full tensors in `scripts/kill_em.py` (s = 1); on the all-radial components, for true metric perturbations, in `scripts/grav.py` (s = 2); on all components, for real non-integer w, in `review/tensors2.py` (both spins). At `x = b`:

(2.3) `R'_w(b) = (w+l+1) R_{w+1}(b)`, `R'_{w+1}(b) = (l-w) R_w(b)`.

R(b) and R'(b) are not both zero. If `m(w) = R'_w(b)/R_w(b)` is finite and nonzero then

(2.4) `m(w) m(w+1) = l(l+1) - w(w+1)`.

## 3. Conserved energy fixes the boundary behaviour up to a finite-dimensional choice [P]

By (H1) and rotation averages, the (l,m) part of an element of S is in S; the set `S_l` of radial pairs Phi (real solutions of (1.1)) with `Phi Y_lm` in S does not depend on m. Fix `l >= s`, one real harmonic, and write an element by its data `(f,g) = (Phi,Phi_t)` at t = 0. `S_l` contains all of `K_l`, the regular data vanishing near b. S_l is closed under `d/dt`: `(f,g) -> (g,-Af)`, `Af = -f_xx + (L/y^2) f`.

Let `z = R_{0,l}`. It is positive, increasing, `Az = 0`. For x = (f,g) in S_l put `a = f(b)/z(b)`, `f0 = f - z a`, `alpha = g(b)/z(b)`, `g0 = g - z alpha`. For k in K_l, `B((z a,0),k) = 0` (integration by parts).

**3a.** `Q(x,x') = B((f0,g),(f0',g')) + (1/2) q(a,a')`, with q a positive semidefinite form on `C = {a(x) : x in S_l}`, a subspace of R^2.
Proof. Define q(x,x') as twice the difference. If a(x) = 0 then x = (f0,g), and cutting f0, g off near b gives `y_n` in K_l converging to x smoothly on interior compacts and in bulk energy (f0(b) = 0). It is Q-Cauchy, so by (H3) `Q(x-y_n) -> 0` and `Q(x,x') = lim B(y_n,x') = lim B(y_n,(f0',g')) = B((f0,g),(f0',g'))`. So q depends only on (a,a'). For general x with the same y_n -> (f0,g): `0 <= Q(x-y_n) -> (1/2) q(a,a)`.

**3b.** Let `H_Q` be the completion of S_l modulo null vectors: `H_Q = H_0 + C/ker q`, where H_0 = {(f0,g): f0 in H^1, f0(b)=0, finite bulk energy}: K_l is dense in H_0, and in 3a `x - y_n -> (0,0,[a])` for every a in C, so nothing is missing. Time translation is an isometric group on it, strongly continuous (on S_l the three components vary continuously), so its generator G is skew-adjoint, with core S_l. On `D(G)`: `g = P0 + z alpha` with P0 in H^1, P0(b)=0, alpha in C well defined, and `G(f0,g,[a]) = (P0,-A f0,[alpha])` (pass to the limit on the core: `z alpha_n = g_n - g0_n` converges in L^2). `Af0` is in L^2, so `f0_x(b)` exists. Put `d = z(b) W f0_x(b) + q a`, a linear form on C. Integration by parts gives, for x, x' in the maximal domain defined below, where G stands for the formal expression `(P0, -A f0, [alpha])`, `2[Q(Gx,x') + Q(x,Gx')] = <alpha,d'> + <alpha',d>` (B carries the factor 1/2), hence on D(G)

(3.1) `<alpha,d'> + <alpha',d> = 0`.

The map `x -> (alpha,d)` is onto `C + C*` on the maximal domain (all (f0,g,[a]) with Af0 in L^2, g in H^1, alpha in C), and an element of that domain lies in D(G*) as soon as it is orthogonal, for the split form (3.1), to the image Lambda of D(G). Since `G = -G*`: the kernel of `(alpha,d)` lies in D(G*) = D(G), so D(G) is exactly the preimage of Lambda; Lambda is isotropic; and any vector orthogonal to Lambda has a preimage in D(G*) = D(G), so Lambda is maximal isotropic. Let E be the projection of Lambda to C. Then `Lambda = {(alpha,d): alpha in E, d|_E = j alpha}` with j a real antisymmetric form on E. In terms of f: `d = z(b) W f_x(b) + T f(b)` with T a real symmetric form on C (`f0_x(b) = f_x(b) - (z_x(b)/z(b)) f(b)`).

*This is where exotic conditions live*: E = 0 or C != E are "frozen" conditions such as `d/dt Phi(b) = 0`; j != 0 is `Phi_x = j Phi_t`. Both conserve energy.

**3c. Modes.** G has compact resolvent (its domain is in H^2 x H^1 near b, with the potential L/y^2 at the centre). Let iw... denote the spectrum by real frequencies w; it is symmetric under w -> -w since everything is real. G is not 0, so some w > 0 occurs. (Averages below are taken of Phi_t, not of Phi: in H_Q the number a is known only modulo ker q, whereas alpha, g and all later time derivatives are determined.) *Every mode `e^{-iwt} R_w v` of G with w != 0 belongs to the complexification of S_l*: for x in S_l the solution `Phi_t` is in S_l, and it and all its derivatives are functions of the orbit in H_Q; its averages `(1/T) int_0^T e^{iwt}(...)dt` converge in all graph norms of G, hence in C-infinity up to b, to the projection on the frequency w. S is closed, and the projection of a core is dense in the finite-dimensional eigenspace.
Such a mode satisfies, by the description of Lambda (a in E since alpha = -iw a):

(3.2) either `R_w(b) = 0` and `<v,E>_W = 0`; or `R_w(b) != 0`, v in E_C, and `m(w) W v + T' v + i w j' v` vanishes on E, with T' real symmetric and j' real antisymmetric (constant multiples of T, j).

## 4. Boost invariance selects the family [P]

**4a. dim E = 1, and E is the Neumann direction.** Take a mode (w,v) in S_l, w > 0, and `m != 0` in the harmonic. By (2.1), degree l, coefficient nonzero because `w+l+1 > 0`, `(w+1, Jv)` is a mode in S_l. (It belongs to S since rotation projections of an element of S are in S; an element of S_l of the form of a mode satisfies (3.2) since S_l is in D(G).) So all `w_n = w+n`, n >= 0, are mode frequencies.
- E = 0: then R_{w_n}(b) = 0 for all n, and (2.3) gives also R'_{w_n}(b)=0 for all n. Impossible.
- dim E = 2: then R_{w_n}(b) != 0 for all n. In a W-orthonormal basis in which T' is diagonal, (3.2) gives `(m+t1)(m+t2) = sigma^2 w^2` at `w = w_n`, with t1, t2, sigma constants. If sigma = 0, m(w_n) is bounded, contradicting (2.4), whose right side tends to -infinity (for large n it is nonzero, so m(w_n) is finite and nonzero). If sigma > 0 let `t=(t1+t2)/2`, `delta=(t1-t2)/2`. Then `m(w_n) = e_n sigma w_n - t + e_n delta^2/(2 sigma w_n) + O(w_n^-2)`, e_n = ±1. Insert in (2.4): order w^2 gives `e_n e_{n+1} sigma^2 = -1`, so sigma = 1 and signs alternate. Order w^0 then gives `e_n t + t^2 - delta^2 = l(l+1)` up to terms tending to 0; both signs occur infinitely often, so t = 0 and `-delta^2 = l(l+1) > 0`. Impossible.
- So dim E = 1, E = R e. Then j = 0, and by (3.2) m(w_n) is a fixed number mu whenever R_{w_n}(b) != 0. By (2.4), for large n two consecutive n cannot both have R != 0 and m != 0; so for infinitely many n one of `R_{w_n}(b)`, `R'_{w_n}(b)` vanishes, and by (2.3) both cases then alternate. Hence mu = 0, i.e. T' vanishes on E x E. A mode with R'(b)=0 has v parallel to e. The next one has vector Je and satisfies `<Je,E>_W = 0`.

So the W-orthogonal complement of E is R Je.

**4b. No frozen part: f(b) in E for all of S_l.** For x in S_l, alpha in E along the orbit, so f(b) mod E is constant in time. Suppose it is not 0. Then C = R^2, `T' ` may couple E to Je. Let `s0 = z p` be static with `p` = f(b)/z(b) + r e, r chosen so that `z(b) W z_x(b) p + T z(b) p` vanishes on e; possible because `T(e,e) = 0` and `z_x(b) <e,e>_W != 0`. Then `Phi - s0` satisfies the homogeneous conditions: value in E, x-derivative W-orthogonal to E. With these conditions A is self-adjoint and strictly positive in L^2 with discrete spectrum, so the time average of `Phi - s0` tends to 0 in C-infinity. So s0 is in S, p not in E. By (2.1) with w = 0 (coefficient (l+1) times nonzero) the mode `(w=1, Jp)` is in S_l. For w = 1 and l >= 1, `R'' = (L/y^2-1)R` with `L/y^2 >= 2`, so R_1 and R_1' are positive on (0,b]: R_1(b), R_1'(b) != 0, contradicting (3.2) with mu = 0.

So every Phi in S_l satisfies: `Phi(b) in R e_l`, `<Phi_x(b), e_l>_W = 0`, i.e. `Phi_x(b) in R J e_l`. The matrix W has disappeared.

**4c. e_l does not depend on l.** `w = l+1`, `R = y^{l+1}`, has R'(b)=0, R(b)=1, so (first two sentences of 4d below, which concern a fixed l and use only 4b) the mode (l+1,e_l) is in S_l. By (2.1), degree l+1, coefficient nonzero, the mode `(w = l+2, e_l)` of degree l+1 is in S_{l+1}, and `R_{l+2,l+1}(b) = 1 != 0`, so e_l is in E_{l+1}.

**4d. S is everything.** For data k in K_l the solution in S_l satisfies the homogeneous conditions of 4b, so it is `cos(t sqrt A) k1 + A^{-1/2} sin(t sqrt A) k2` with A the positive self-adjoint operator defined by these conditions. K_l is dense in L^2, so time averages give every eigenmode of A in S_l. Smooth solutions with these conditions are C-infinity limits of finite sums of eigenmodes, first at fixed (l,m), then summing over (l,m).

With `e = (cos th0, sin th0)`: `Phi(b)` parallel to e and `Phi_x(b)` parallel to Je is (1.3) with `(a,b') = (sin th0, -cos th0)`. So `S = S_[a:b']`. Different [a:b'] give different e, hence different S. QED

## 5. Remarks

1. Locality of the boundary condition is a consequence, not an assumption, once S is closed and invariant.
2. The hypothesis (H3, closability) is Assumption 3(iv) of Ishibashi and Wald (gr-qc/0305012) [C, read by the referee pass], the reference by which conservative dynamics is defined in this literature. They ask for the energy only on the span of the time translates of solutions with compactly supported data; we ask for it on all of S. The closability clause excludes extra degrees of freedom on the boundary. It is needed for step 3a. For local conditions the result holds without any energy hypothesis (LOCAL-CASE.md). In the non-local case we do not claim it without closability.
3. The proof excludes `Phi_x = ± Phi_t`-type gyroscopic conditions (sigma = 1), which conserve energy and pass the leading-order test. Only the order w^0 term kills them.
4. Not covered: Yang-Mills and nonlinear gravity, for which Wald and Wang state analogous conjectures; AdS_D with D > 4.

## 6. What was checked, and what was not

- An adversarial pass by a separate AI agent, with its own programs (`review/`), found no fatal error; its corrections are included. No human expert has reviewed this text.
- `lean/Adsb.lean` (Lean and Mathlib v4.37.1, no `sorry`, standard axioms) proves the algebraic core of 4a: given (2.3), that R(b) and R'(b) do not both vanish, and the scalar consequences of (3.2), dim E = 0 and dim E = 2 are impossible and mu = 0 when dim E = 1. The field equations, (2.1), section 3 and 4b-4d are not formalized.
- Eq. (220) of Wald-Wang (gravitational energy) is cited, not recomputed.
- Most fragile point: the closability clause in (H3). For local conditions the result holds without any energy hypothesis (LOCAL-CASE.md). In the non-local case we do not claim it without closability.
- Priority. For local boundary conditions, which is how Wald and Wang state their conjectures, a much shorter argument that needs no energy was given for Maxwell fields in a public comment on [physics-commons #15280](https://github.com/OpenRSI-Foundation/physics-commons/issues/15280), posted before this work. We restate it in LOCAL-CASE.md and note that it also covers linearized gravity. No priority is claimed for the local Maxwell case. PROOF.md is needed only for solution spaces that satisfy no finite-order linear relation at any boundary point. The literature on massless representations of so(2,3) was not searched exhaustively.
