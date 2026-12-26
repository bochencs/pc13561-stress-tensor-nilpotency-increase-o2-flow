# Stress-tensor nilpotency increases from 3 to 5 in a mass deformation of the free \(O(2)\) theory

## 1. The flow

The conjecture in [PC-013561](https://openrsi.foundation/openrsi-physics/data/commons/p/678.json) and [Deb, Meneghelli and Rastelli, Conjecture 2](https://arxiv.org/pdf/2503.05975) fails for an ordinary disconnected gauge group. Both endpoints have finite nilpotency index. In four dimensions take
\[
 \boxed{\quad \mathcal N=4\ O(2)
   \ \xrightarrow{\ \mathcal N=2\ {\rm hypermultiplet\ mass}\ }\ 
              \mathcal N=2\ {\rm pure}\ O(2),
          \qquad n_{\rm UV}=3,\quad n_{\rm IR}=5.\quad}
\]

Use \(O(2)=U(1)\rtimes\mathbb Z_2\) and work at the origin. The connected adjoint action on its one-dimensional Lie algebra is trivial. A reflection acts by minus one. The UV theory consists of a free abelian \(\mathcal N=2\) vector and a full hypermultiplet neutral under \(U(1)\), with the **same** sign reversal gauged on both. All supercharges commute with the sign. The quadratic superpotential \(m\widetilde Q Q\) is invariant and is the usual \(\mathcal N=2\) mass. It removes the whole hypermultiplet without breaking the gauge group. No massless matter remains.

[Argyres and Martone, §2, (2.1)–(2.2)](https://arxiv.org/pdf/1611.08602#page=7) describe these theories and the neutral-hyper mass. Their [discussion of the \(I_0^*\) series](https://arxiv.org/pdf/1611.08602#page=20) explicitly lists the flow from \(\mathcal N=4\ O(2)\) to pure \(\mathcal N=2\ O(2)\). They separately list a flow with a sign-even, decoupled hypermultiplet. Here the hypermultiplet is sign-odd. The known flow supplies the physical input. The new comparison requires the \(C_2\) algebra of the simultaneous projection.

There is no running abelian coupling from charged matter and no continuous projection on the free color labels. Both theories are free locally on the cover. The disconnected component acts in the real sign representation, with four Weyl fermions in the UV and two in the IR. A direct anomaly check on spin spacetime pairs them into vectorlike pairs for the sign. They are neutral under the connected component. The Maxwell field implements ordinary charge conjugation by the \(O(2)\) bundle. One can use the ordinary finite gauging with no added local degrees of freedom. The symmetry commutes with the preserved supercharges.

A local operator in four dimensions has a linking \(S^3\) with no nontrivial flat sign bundle. There are no local twisted sectors. Also the \(U(1)\) bundles on this sphere are topologically trivial. Finite averaging selects the invariant states and commutes with Schur cohomology. OPEs of invariant local fields are computed on the free cover. See [Deb et al., §§2.4–2.6](https://arxiv.org/pdf/2503.05975#page=9) for the free systems and discrete projection. In particular
\[
 V_{\rm UV}=({\rm Sb}\otimes {\rm SF})^{\mathbb Z_2},
 \qquad V_{\rm IR}={\rm SF}^+ .
\]
Here \({\rm Sb}\) is one symplectic-boson pair, and \({\rm SF}\) is one symplectic-fermion pair. On the UV side mixed bilinears survive. The invariant algebra must be formed **before** taking the derivative quotient.

For the IR side [Adamović and Čeperić, Proposition 5.4](https://arxiv.org/pdf/2005.13842#page=20) gives nilpotency degree five for the stress tensor in \(P({\rm SF}(1)^+)\), their notation for the \(C_2\) quotient. This is also [Deb et al., (2.31)](https://arxiv.org/pdf/2503.05975#page=11). Thus \(t_{\rm IR}^4\ne0\) and \(t_{\rm IR}^5=0\). Sections 2–5 compute the UV order directly. Section 6 independently verifies the IR order.

## 2. Free-field notation

Take fields \(X,Y\) of weight \(1/2\) and \(P,M\) of weight one. The first pair is bosonic, the second fermionic. Use
\[
 X(z)Y(0)\sim z^{-1},\qquad P(z)M(0)\sim z^{-2},
\]
with minus signs in the reverse orders. The other pairings are regular. The sign gauging keeps precisely the states with an even total number of elementary fields. Use divided derivatives
\(X_j=\partial^j X/j!\), and the same notation for all four fields, dropping subscript zero.

A string of elementary letters inside a bracket always denotes **one fully Wick-ordered monomial** followed by passage to \(R=V_{\rm UV}/C_2(V_{\rm UV})\). Distinct brackets juxtaposed denote the commutative product in \(R\), induced by the regular OPE coefficient. For invariant Wick monomials \(A,B\), let \(D(A,B)\) denote the class of the coefficient of \(z^1\) in \(A(z)B(0)\). Thus \(D(A,B)=0\), since it comes from \(A_{(-2)}B\). We use only such relations and total derivatives of invariant fields.

For reproducibility the elementary contraction formula, if \(U(z)V(0)\sim \epsilon z^{-p}\), is
\[
 U_i(z)V_j(0)\sim
   \epsilon(-1)^i\frac{(p+i+j-1)!}{(p-1)!\,i!\,j!}\ z^{-p-i-j}.
 \tag{1}
\]
An uncontracted \(U_i(z)\) contributes \(\binom{i+s}{i}U_{i+s}z^s\). Fermionic interchanges have the ordinary exterior sign. A total derivative gives
\[
 [U_i V_j]=(-1)^j\binom{i+j}j[U_{i+j}V].                           \tag{2}
\]
For a mixed quartic \([X_iY_j P_k M_l]\), one may apply (2) separately to each pair. Indeed the derivative of either bilinear has zero class, and its regular product with the other bilinear has no contractions. No derivative of a single non-invariant field is set to zero.

The conformal vectors on the cover are
\[
 T_B=\tfrac12(:XY_1:-:X_1Y:),\qquad T_F=-:PM: .
\]
Their sum is the invariant stress tensor. Set
\[
 a=[T_B]=-[X_1Y],\quad b=[T_F]=-[PM],\quad
 B_j=[X_jY],\quad F_j=[P_jM],\quad t=a+b.
\]

## 3. Weight four

We first compute
\[
           a^2=-10 B_3,\qquad b^2=-2 F_2,\qquad ab=-B_3-F_2.
 \tag{3}
\]
For the first identity let \(H=[XX_1YY_1]\) and \(K=[X_1X_1YY]\). Formulae (1)–(2) give
\[
 \begin{aligned}
  0=D(XY,X_1Y)&=H+K+2B_3,\\
  0=D(XX,YY_1)&=2H-4B_3,\\
       [X_1Y]^2&=K-6B_3 .
 \end{aligned}
\]
For instance the two contraction corrections in the last line are
\(-[X_1Y_2]-3[X_3Y]\). This gives \(a^2=-10B_3\). The regular product of \(PM\) with itself has no uncontracted term by fermionic antisymmetry, and is \(-[P_2M]-[PM_2]\). This proves the second equality.

For the mixed term,
\[
     0=D(XP,YM)=[X_1YPM]+[XYP_1M]+F_2+B_3 .
\]
Apply the symplectic rotation \(X\mapsto Y,\ Y\mapsto-X\), leaving \(P,M\) unchanged. It preserves the invariant algebra and its derivative ideal. The term \([XYP_1M]\) changes sign, while the other three terms are fixed by (2). Averaging removes that term. The first term equals \(ab\), proving (3). In particular
\[
                         10ab=a^2+5b^2 .                          \tag{4}
\]

## 4. Weight six

### 4.1. A pure-boson relation

Put
\[
  U=[X_1X_2YY_1],\quad V=[X_2X_2YY],\quad
  W=[XX_3YY_1],\quad Z=[X_1X_3YY] .
\]
Four bilinear derivative products suffice. Their full expansions after (2) are
\[
\begin{array}{c|l}
 \text{zero class} & \text{expansion}\\ \hline
 D(X_1Y,X_2Y) & U+2V+5B_5\\
 D(XX_2,YY_1) & 3W+U-22B_5\\
 D(X_1X_2,YY) & 3Z+2V-10B_5\\
 D(XY,X_3Y)   & W+Z+9B_5 .
\end{array}                                                        \tag{5}
\]
For example the second row has contraction part \(7[X_4Y_1]+13[X_5Y]\). The other three rows have contraction parts
\(-[X_2Y_3]-5B_5,\ -10B_5,\ [X_3Y_2]-B_5\), respectively. These follow from (1). Taking rows with coefficients \(1,-1,-1,3\) leaves \(64B_5=0\).

### 4.2. Mixed relations

Write \(L_s=[X_s Y P_{3-s} M]\) for \(0\le s\le3\). For \(s+j=2\), the coefficient of \(z^1\) in the product of \(X_sP_j\) with \(YM\) gives
\[
 0=(s+1)L_{s+1}+(j+1)L_s+
       (-1)^s\binom4j F_4+
       (-1)^j(j+1)\binom5s B_5 .                                 \tag{6}
\]
The first two terms come from the first Taylor powers. The \(X_s,Y\) contraction leaves the \(P_j\) Taylor coefficient at power \(s+2\). The \(P_j,M\) contraction leaves the \(X_s\) coefficient at power \(j+3\). A double contraction has only negative powers.

The rotation used in §3 sends \(L_s\) to \((-1)^{s+1}L_s\), by (2) on the bosonic pair. Both \(B_5,F_4\) are fixed. Average each of (6) and its rotated version. With \(B_5=0\) the resulting three equalities are
\[
             L_1+6F_4=0,\qquad 2L_1-4F_4=0,\qquad
                           3L_3+F_4=0 .
\]
Hence \(F_4=L_3=0\).

By (3) and regular multiplication of the independent pairs,
\[
       a^2 b=10 L_3=0 .
\]
We also have \(b^3=2[PM][P_2M]=-18 F_4=0\). Indeed the regular product in this expression is \(-[P_2M_2]-3[P_4M]\), and (2) gives \([P_2M_2]=6F_4\). Multiplying (4) first by \(b\) and then by \(a\) now gives \(ab^2=a^3=0\). Thus \(t^3=0\).

## 5. The square survives

For completeness, define a weight-four linear functional on the invariant **free states** by the following nonzero values on the fully Wick-ordered basis:
\[
 \begin{array}{c|rrrrr}
 \text{monomial}&P_2M&P_1M_1&PM_2&X_1YPM&XY_1PM\\ \hline
 \ell&1&-2&1&-1&1 .
 \end{array}
\]
All other basis monomials have value zero. Order the elementary fields as \(X,Y,P,M\), and order derivatives increasingly within each species. The free oscillator basis makes this unambiguous.

The functional kills all total derivatives. Only the derivatives of \(P_1M,PM_1,XYPM\) can reach the displayed monomials, and their contributions cancel. A weight-four \(A_{(-2)}B\) requires input weights summing to three. Skew symmetry allows interchanging the inputs up to sign and total derivatives. There are no invariant states of weight \(1/2\). The vacuum case is covered by derivatives.

At weights \(1,2\) the first input is a boson bilinear. To reach a displayed monomial the second input must be \(PM\). Only the balanced pair \(XY\) can then contribute, giving \(X_1YPM+XY_1PM\), which is killed. At weights \(3/2,3/2\) the inputs are mixed bilinears. The only balanced pairs, up to order, are \(XP,YM\) and \(XM,YP\). Here balanced means equal numbers of \(X,Y\) and equal numbers of \(P,M\). Contractions preserve both differences. For the first pair, the \(-1\) from \(X_1YPM\) cancels the \(+1\) from \(P_2M\). For the second pair both signs reverse. This exhausts \(C_2(V_{\rm UV})\) at weight four.

Thus (3) gives
\[
                    \ell(t^2)=-4\ne0 .
\]
Consequently \(n_{\rm UV}=3\). The mass flow increases the index to \(5\). The mixed invariant fields used in (6) disappear when the hypermultiplet becomes massive. The increase is compatible with the separate tensor-product formula for genuinely decoupled local sectors. The two fields on the UV cover are subject to a common finite projection.

## 6. Direct check of the triplet index

Here is a short verification of the IR order using the same OPE convention. It gives an independent check of the published degree quoted in §1. In this section all classes are taken in \(R_{{\rm SF}^+}\). In particular the mixed relations (6) are unavailable. Write \(F_j=[P_jM]\), \(b=-F_0\). For even \(j\ge0\), the regular product of \(PM\) and \(P_jM\) is
\[
          -[P_jM_2]-(j+1)F_{j+2}.
\]
The uncontracted term vanishes by antisymmetry. Therefore
\[
     bF_j=\frac{(j+1)(j+4)}2 F_{j+2},\qquad
     b^4=-360 F_6,\qquad b^5=-12600 F_8 .
\]
Put \(V=[P_1P_4MM_1]\), \(W=[P_2P_3MM_1]\). Formulae (1)–(2) give
\[
\begin{aligned}
 0=D(P_3M,P_1M_1)&=4V+400F_8,\\
 0=D(P_3M,P_2M)&=-W-56F_8,\\
 0=D(P_1P_3,MM_1)&=4V+2W-512F_8 .
\end{aligned}
\]
The three contraction terms before (2) are
\(20[P_1M_7]-70[P_7M_1]\),
\(4[P_2M_6]-168F_8\), and
\(42[P_7M_1]-176F_8\).
Substitution in the third line gives \(-1024 F_8=0\).

To see that \(F_6\) survives, define a functional \(\ell_8\) at weight eight. On \(P_iM_{6-i}\) set its value to \((-1)^i\binom6i\). The remaining nonzero values are
\[
\begin{array}{c|rrrrr}
 & PP_1MM_3 & PP_1M_1M_2 & PP_2MM_2 & PP_3MM_1 & P_1P_2MM_1\\\hline
 \ell_8&-16&-12&30&-16&-12.
\end{array}
\]
It is invariant under \(P\mapsto M,\ M\mapsto-P\). It kills total derivatives of bilinears by (2). The only balanced quartic derivative to check up to that rotation comes from \(PP_1MM_2\). Its value is \(2(30)-12+3(-16)=0\).

For a derivative product of two non-vacuum invariant inputs, their weights sum to seven. Each has weight at least two. Four letters in one input would already weigh at least six by antisymmetry. Therefore both are bilinears. Up to the rotation and skew symmetry the balanced cases are the rows below. The two columns give the values of \(\ell_8\) on the uncontracted and single-contraction terms of the coefficient of \(z^1\), computed from (1).
\[
\begin{array}{c|rr}
 (A,B) & \text{uncontracted} & \text{single contraction}\\\hline
 (PM,PM_3)&-16&16\\
 (PM,P_1M_2)&12&-12\\
 (PP_1,MM_2)&60&-60\\
 (P_1M,PM_2)&48&-48\\
 (P_1M,P_1M_1)&-24&24\\
 (P_1M,P_2M)&-12&12 .
\end{array}
\]
The other charges vanish automatically. Thus \(\ell_8\) descends to the quotient and \(\ell_8(F_6)=1\). This proves \(n_{\rm IR}=5\) directly.

## 7. Further mass flows

The increase persists with any \(m\ge1\) sign-odd full hypermultiplets neutral under the connected \(U(1)\), by giving all of them invariant masses. Use \(X^{(i)},Y^{(i)}\) for the \(i\)-th pair. Write \(a_i=[T_B^{(i)}]\) and \(B^{(i)}_3=[X^{(i)}_3Y^{(i)}]\). Every calculation involving just one pair and the fermions still applies because the corresponding invariant subalgebra maps into the full one. In particular \(a_i^3=a_i^2b=a_i b^2=b^3=0\).

For \(i\ne j\), take
\[
      D\big(X^{(i)}_1X^{(j)},\ Y^{(i)}Y^{(j)}\big)=0 .
\]
Its contraction terms are \(-B^{(j)}_3+3B^{(i)}_3\). The uncontracted terms are \(a_i a_j\) and \(2[X^{(i)}_2Y^{(i)}X^{(j)}Y^{(j)}]\). The second term changes sign under the symplectic rotation in pair \(j\), while the others stay fixed. Averaging and exchanging \(i,j\) therefore give
\[
     B^{(i)}_3=B^{(j)}_3,\qquad a_i a_j=-2B^{(i)}_3=a_i^2/5 .
\]
This kills every cubic product of the \(a_i,b\). In particular \(a_i^2a_j=a_i^3/5=0\) for \(i\ne j\), and three distinct indices reduce to this case. The weight-four functional of §5 extends by assigning the same two mixed entries to each pair. The independent charge balances in each hypermultiplet pair exclude other contributions. Its value on the total square is \(-2-2m\ne0\). Thus all these UV theories have order three and flow to the same order-five endpoint.

There is also no universal additive bound on the increase. Taking \(k\) decoupled copies of the original mass flow with independent sign groups gives orders \(2k+1\) and \(4k+1\) by [the tensor-product formula](https://arxiv.org/pdf/2503.05975#page=10).

## Independent finite checks

[check_13561.py](check_13561.py) computes the full derivative span in the neutral charge sector at the required weights by exact rational arithmetic. It checks the conformal powers by both Wick contraction and the Virasoro commutator. For the simultaneous sign invariant the derivative subspace has rank \(16\) in dimension \(20\) at weight four and rank \(79\) in dimension \(81\) at weight six. For the vector sign invariant it has rank \(11\) in dimension \(12\) at weight eight and rank \(23\) in dimension \(23\) at weight ten. Membership of the relevant stress powers agrees with the proof and the published triplet result. The analytic proof of the UV order does not require this computation.
