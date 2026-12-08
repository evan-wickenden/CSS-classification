# Uniform FCC reduction to the residual constraint matrix

Codex wrote this derivation at Mike's request on 2026-12-08. The accompanying Python certificate checks its integral matrix identities.

## Source input and conventions

We start with the FCC plane-charge exact sequence in the $Z$ sector, labeled by violated stabilizers. The generators, transverse translations and constraint map below come from Eqs. (73)–(88) of [*Planon-modular fracton orders*, §V.6](https://arxiv.org/html/2412.14320v2#S5.SS6).

Fix $D=\mathbb Z/n$ with $n\geq 2$. Restrict the FCC translation group $\langle xy,yz,zx\rangle$ to the simple cubic sublattice $\langle x^2,y^2,z^2\rangle$. For each of the three $\{100\}$ orientations $\mu=x,y,z$, the plane-charge module has four Laurent generators $q_{\mu a}$. Each of the four $\{111\}$ orientations has one Laurent generator $s_a$. In each orientation $t$ denotes the transverse translation. The constraint module is free over $D$ on the twenty generators $\mathfrak q_{\mu a},\mathfrak d_a,\mathfrak s_a$.

The source orders its diagonal labels as $(0,1,2,3)=(z^+,x^+,y^+,3)$. For $(\mu,\nu,\rho)$ a cyclic permutation of $(x,y,z)$, let $a^\mu$ be the image of $a$ under the permutation $(\mu^+\ 3)(\nu^+\ \rho^+)$. Set $\varepsilon_{\mu a}=-1$ for $a=\mu^+$ or $3$, and $+1$ otherwise. Write $\mathfrak q_a=\sum_\mu\mathfrak q_{\mu a}$ and let $\mathfrak q,\mathfrak d,\mathfrak s$ denote the sums of $\mathfrak q_a,\mathfrak d_a,\mathfrak s_a$ over all four values of $a$.

The source gives the constraint images of the translates:

$$
\begin{aligned}
\omega(t^k q_{\mu a})&=\mathfrak q_{\mu a}-k\varepsilon_{\mu a}\mathfrak d_{a^\mu},\\
\omega(t^{2r}s_a)&=\mathfrak s_a-2r\mathfrak s-r(\mathfrak q+\mathfrak d-\mathfrak d_a),\\
\omega(t^{2r+1}s_a)&=-\mathfrak s_a+(2r+1)\mathfrak s+\mathfrak q_a+r(\mathfrak q+\mathfrak d_a).
\end{aligned}
$$

The parity index $r$ is an integer, so these formulas apply at even and composite fusion orders.

## Coarsening and splitting off layers

Set $L=2n$ and pass to $\langle x^{2L},y^{2L},z^{2L}\rangle$. In each orientation put $u=t^L$ and write $T=D[u^{\pm1}]$ for its coarse transverse ring. Restriction of scalars gives the $T$-bases $t^kq_{\mu a}$ and $t^ks_a$ with $0\leq k<L$. The resulting ranks are $4L=8n$ in each $\{100\}$ orientation and $L=2n$ in each $\{111\}$ orientation.

The constraint images above are $L$-periodic modulo $n$, so all coarse translations act trivially on the constraint module. Equivalently, the source translation matrices $U_x,U_y,U_z$ obey $(U_\mu^2-I)^2=0$ over the integers, giving $U_\mu^{2n}=I+n(U_\mu^2-I)\equiv I\bmod n$. The script checks nilpotence, commutation, and equivariance over the integers. The self-similar RG step in the source uses a different blocking factor of $2n+1$.

For each $q_{\mu a}$, retain $q_{\mu a}$ and $tq_{\mu a}$. Replace every other residue-basis vector by

$$
p_{\mu a,k}=t^kq_{\mu a}-(1-k)q_{\mu a}-k t q_{\mu a},\qquad 2\leq k<L.
$$

These generators lie in $\ker\omega$ because $\omega(t^kq_{\mu a})$ is affine in $k$. For each $s_a$, retain $s_a,ts_a,t^2s_a,t^3s_a$. For each remaining exponent less than $L$, take

$$
\begin{aligned}
p_{a,2r}&=t^{2r}s_a-(1-r)s_a-r t^2s_a,\\
p_{a,2r+1}&=t^{2r+1}s_a-(1-r)ts_a-r t^3s_a,\qquad r\geq 2.
\end{aligned}
$$

These generators also lie in $\ker\omega$ because $\omega(t^ks_a)$ is affine in $r$ within each parity. Both changes of basis are triangular with diagonal entries one over $T$, hence invertible at every fusion order. For $n=2$, all four diagonal generators are retained.

Writing $T_\mu$ and $T_a$ for the respective transverse rings, the retained generators span $Q'$ and the replacement generators span $P$, with

$$
Q=P\oplus Q',\qquad \omega(P)=0,\qquad
P_\mu\cong T_\mu^{8n-8},\qquad P_a\cong T_a^{2n-4}.
$$

Thus $\ker\omega=P\oplus\ker(\omega|_{Q'})$. The summand $Q'$ is a Laurent module over the coarse translations. The earlier weighted-QSS calculation uses a finite quotient $Q/S^{(1)}$ with the same retained coordinates and a different translation action.

## The retained basis and the displayed matrix

For each $\{100\}$ orientation, use the ordered retained basis

$$
q_{\mu 0},\ldots,q_{\mu 3},\quad r_{\mu 0},\ldots,r_{\mu 3},
\qquad r_{\mu a}=\varepsilon_{\mu a}(1-t)q_{\mu,a^\mu}.
$$

The constraint images are $\mathfrak q_{\mu a}$ and $\mathfrak d_a$, respectively. Subtracting the first block from the second and applying a signed permutation gives an integral unimodular change from the original $q_{\mu a},tq_{\mu a}$ basis.

For each $\{111\}$ orientation, use

$$
s_a,\quad ts_a,\quad (1+t)^2s_a,\quad (t-1)(1+t)^2s_a.
$$

In the basis $s_a,ts_a,t^2s_a,t^3s_a$ the change has determinant one and is given by

$$
\begin{pmatrix}
1&0&1&-1\\
0&1&2&-1\\
0&0&1&1\\
0&0&0&1
\end{pmatrix}.
$$

The constraint images of the new vectors are, in order,

$$
\mathfrak s_a,\quad
\mathfrak q_a+\mathfrak s-\mathfrak s_a,\quad
2\mathfrak q_a-\mathfrak q+\mathfrak d_a-\mathfrak d,\quad
2\mathfrak d_a-\mathfrak d.
$$

Order the constraint basis in five blocks $\mathfrak q_{x a},\mathfrak q_{y a},\mathfrak q_{z a},\mathfrak d_a,\mathfrak s_a$, with $a$ increasing from zero to three in each block. Let $J$ be the $4\times4$ matrix of ones, $F=2I-J$ and $E=F-I$. The three kinds of diagonal blocks in the manuscript matrix are

$$
M_a=(0,e_a,Fe_a,0),\qquad
D_a=(0,0,Ee_a,Fe_a),\qquad
H_a=(e_a,-Ee_a,0,0).
$$

Here $e_a$ is the $a$th standard basis vector. Since coarse translations act trivially on the target, $\omega|_{Q'}$ first augments each $T_a$ coordinate at $u=1$, then applies the matrix.

## Diagonal orientation labels

The source specifies the diagonal planar subgroups by $zx^{\pm1},zy^{\pm1}$, whereas the manuscript specifies their ideals by $z-x^{\pm1},z-y^{\pm1}$. For source label $a=0$, $z$ acts inversely to $x$ and $y$. For $a=3$, all three translations act alike. The manuscript's $(++,+-,-+,--)$ ordering therefore corresponds to the source labels $(3,2,1,0)$.

Apply this reversal to the four $a$ coordinates in every $\mathfrak q_{\mu a},\mathfrak d_a,\mathfrak s_a$ block and in the corresponding retained domain basis. Both $F$ and $E$ are invariant under simultaneous row and column permutations of their four labels. The script verifies the resulting equality and compares every entry in manuscript order with the matrix supplied by `models.fcc.omega_prime()` to the decomposition script.

## Reproduction

Run these commands from the suite root:

```sh
mkdir -p build
python3 scripts/verify_fcc_reduction.py --json build/fcc-reduction.json
cmp build/fcc-reduction.json certificates/fcc-reduction.json
```

Omitting `--json` runs all checks in memory. The certificate records the translation matrices, the raw retained matrix, the basis change and inverse, the reduced matrix, and the diagonal-label conversion. Its contents reproduce the Section 7 handoff export byte for byte. The [FCC decomposition script](../scripts/fcc_decompositions.py) checks the subsequent decomposition of this matrix.
