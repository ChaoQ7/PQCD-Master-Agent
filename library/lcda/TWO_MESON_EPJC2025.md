# P-wave two-meson light-cone distribution amplitudes

2026-11-19: imported the supplied scalar models into the current six reference
records and twenty explicit charge-channel records. Stored polynomials now use
`t=2*z-1`; the s/a prefactors carry compensating minus signs. Parameter values,
errors, field/fraction definitions, charge coefficients and projector normalizations
are unchanged. Kpi twist-2 retains `+a1*c1` in this supplied convention; see section 4
for the resulting change of the odd term relative to the previous stored model.
No external sign-conversion registry or runtime moment converter is required.

2026-11-18: all six projectors and scalar records include indexed field, fraction and
charge-conjugation metadata. See [field conventions](FIELD_CONVENTIONS.md).
The mass-centered zeta definition below is retained for Kpi; it is not the raw
daughter momentum fraction. Unitary C preserves the complex time-like form factors
and the original daughter slots. X-amplitude now binds the two-field definitions and actual DA arguments;
X-resummation preserves that fraction chart and its dual transverse coordinates.
No extra DA parity or daughter-exchange sign is inserted.

Source: Da-Cheng Yan, Hsiang-nan Li, Zhou Rui, Zhen-Jun Xiao and Ya Li,
*Improved global determination of two-meson distribution amplitudes from multi-body B decays*,
European Physical Journal C **85**, 444 (2025).
DOI: [10.1140/epjc/s10052-025-14130-z](https://doi.org/10.1140/epjc/s10052-025-14130-z).
Original PDF supplied by the user: `/Users/liya/work/成果/一作/njau/EPJC85-444(2025).pdf`.

This is a focused LCDA reference and companion library, not a complete paper summary.
It covers the P-wave ππ, Kπ and KK pairs, their longitudinal and transverse projectors,
and all 18 twist-2/twist-3 scalar DAs in Eqs. (17)–(36). It does not define S- or D-wave DAs.
Projector equations retain the paper's conventions. Scalar equations below use
the explicitly stated stored polynomial convention; implementation choices and
model-convention updates are not additional results claimed by the paper.

## 1. Files and intended use

| File | Content |
| --- | --- |
| `LCDA_2M_P.cq` | Six reference projectors and twenty explicit charge-channel projectors |
| `NLCDA_2M_P.cq` | Matching 26 scalar records, central values and quoted errors |
| `TWO_MESON_FORM_FACTORS_P.cq` | Standalone complex form-factor registry: RBW, GS, mixing, widths and inputs |
| `TWO_MESON_EPJC2025.md` | Definitions, line shapes, normalization and binding instructions |

The projector and scalar CQ files are UTF-8 JSON arrays, following this directory's projector/scalar separation.
Load them explicitly: the existing default eight-file numerical library and the single-meson
`LCDA.cq` are not extended automatically. These are external-state data, not a complete
three-/four-body amplitude implementation.

## 2. Kinematics and notation

Use light-cone components with $a\cdot b=a^+b^-+a^-b^+-\boldsymbol a_T\cdot\boldsymbol b_T$.

| Symbol | Meaning / binding |
| --- | --- |
| $\mathcal P$ | ππ, Kπ or KK pair; intermediate vector is respectively ρ, K* or φ |
| $p=p_1+p_2$ | Pair momentum; `p`, `p1`, `p2` are four-vectors |
| $s=\omega^2=p^2$ | Pair invariant mass squared, in GeV²; `omega` is positive and in GeV |
| $z$ | Parton momentum fraction, $0<z<1$ |
| $t=2z-1$ | Stored DA polynomial variable, not the hard scale |
| $\zeta$ | Meson angular variable defined below; not exactly $p_1^+/p^+$ for unequal masses |
| $N_c=3$ | `nc`; separate from the fitted $N_{\mathcal P}$ |
| $F^{\parallel,\perp}_{\mathcal P}(s)$ | Dimensionless, generally complex, time-like form factors |
| $\epsilon_L,\epsilon_T$ | Pair polarization vectors, `eps_l`, `eps_t`, as printed in Eqs. (17),(18) |
| $n_-$ | Reference lightlike vector, `nminus`; with $p\cdot n_-\ne0$ |

Set $r_i=m_{P_i}^2/m_B^2$ and $\eta=s/m_B^2$. The pair travels in the plus direction.
For the bachelor mass ratio $r_3$, Eq. (2) gives

$ f_\pm=\frac12[1+\eta-r_3\pm\sqrt{(1-\eta)^2-2r_3(1+\eta)+r_3^2}],\quad p=\frac{m_B}{\sqrt2}(f_+,f_-,\boldsymbol0_T). $

The longitudinal polarization is, Eq. (3),

$ \epsilon_L=\frac{1}{\sqrt{2\eta}}(f_+,-f_-,\boldsymbol0_T),\quad p\cdot\epsilon_L=0,\quad\epsilon_L^2=-1. $

Equations (4)–(6) imply

$ \frac{p_1^+}{p^+}=\zeta+\frac{r_1-r_2}{2\eta},\quad \alpha=\frac{(r_1-r_2)^2}{4\eta^2}-\frac{r_1+r_2}{2\eta},\quad |\boldsymbol p_{1T}|^2=s[\zeta(1-\zeta)+\alpha]. $

$ \beta_{12}=\sqrt{1-2\frac{r_1+r_2}{\eta}+\frac{(r_1-r_2)^2}{\eta^2}},\quad 2\zeta-1=\beta_{12}\cos\theta,\quad \frac{1-\beta_{12}}2\le\zeta\le\frac{1+\beta_{12}}2. $

Here θ is the polar angle of $P_1$ in the pair rest frame.
The derived identity $\sqrt{\zeta(1-\zeta)+\alpha}=\beta_{12}\sin\theta/2$
holds for $0\le\theta\le\pi$. Check $s\ge(m_{P_1}+m_{P_2})^2$ before using these expressions.

## 3. Projectors, Eqs. (17),(18), PDF page 4

The bare longitudinal projector is

$ \Phi^L_{\mathcal P}=\frac{1}{\sqrt{2N_c}}\left[\omega\slashed\epsilon_L\phi^0_{\mathcal P}+\omega\mathbf1\phi^s_{\mathcal P}+\frac{\slashed p_1\slashed p_2-\slashed p_2\slashed p_1}{\omega(2\zeta-1)}\phi^t_{\mathcal P}\right](2\zeta-1).\tag{17} $

The bare transverse projector is

$ \Phi^T_{\mathcal P}=\frac{1}{\sqrt{2N_c}}\left[\gamma_5\slashed\epsilon_T\slashed p\phi^T_{\mathcal P}+\omega\gamma_5\slashed\epsilon_T\phi^a_{\mathcal P}+i\omega\frac{\epsilon^{\mu\nu\rho\sigma}\gamma_\mu\epsilon_{T\nu}p_\rho n_{-\sigma}}{p\cdot n_-}\phi^v_{\mathcal P}\right]\sqrt{\zeta(1-\zeta)+\alpha}.\tag{18} $

All scalar functions here have arguments $(z,s)$. The superscript $T$ identifies a
**twist-2** transverse DA; lowercase $t$ identifies a **twist-3** longitudinal DA.
The scalar functions $\phi^{0,T}$ have twist 2; $\phi^{s,t,a,v}$ have twist 3.

CQ transcription details:

- The common projector normalization is `1 / Sqrt(2 * nc)`. The scalar DAs have their own
  additional $1/\sqrt{2N_c}$, as printed in the paper. Both factors must be retained.
- The last longitudinal term has been algebraically multiplied by the outside angular
  factor, removing the artificial $1/(2\zeta-1)$ singularity at $\zeta=1/2$.
- `epsilon_gamma_epst_p_nminus` denotes the **matrix**
  $\epsilon^{\mu\nu\rho\sigma}\gamma_\mu\epsilon_{T\nu}p_\rho n_{-\sigma}$,
  without $i$, $\omega$, $\gamma_5$ or the denominator. Its CQ `definitions` entry is
  `EpsilonGamma(eps_t,p,nminus)`; the tools use $\epsilon^{0123}=+1$ and metric $(+---)$.
  This is an explicit backend convention; the paper does not separately state that sign.
  All epsilon-dependent bases must use the same convention. It is a Dirac matrix,
  not an ordinary scalar input or the single-vector-meson gamma5 alias.
- Matrix order and polarization notation are preserved from the paper. Crossing or
  bra/ket conventions and complex conjugation must be fixed in the consuming task.
- The angular factors occur in the projectors only. Do not multiply them into the scalar DAs again.

## 4. All scalar DAs, Eqs. (19)–(36), PDF pages 4–5

For a compact but complete transcription, define

$ D=\sqrt{2N_c},\quad C_1=3t,\quad C_2=\frac32(5t^2-1),\quad Q=10z^2-10z+1. $

The six functions for **each** pair are

$ \phi^0=\frac{3F^\parallel}{D}z(1-z)A_0,\quad \phi^s=-\frac{3F^\perp}{2D}tA_s,\quad \phi^t=\frac{3F^\perp}{2D}t^2A_t, $

$ \phi^T=\frac{3F^\perp}{D}z(1-z)A_T,\quad \phi^a=-\frac{3F^\parallel}{4D}tA_a,\quad \phi^v=\frac{3F^\parallel}{8D}A_v. $

Every shape factor is listed below; a `1` means the retained asymptotic form.

| Pair | $A_0$ | $A_s$ | $A_t$ | $A_T$ | $A_a$ | $A_v$ | Original equations |
| --- | --- | --- | --- | --- | --- | --- | --- |
| ππ | $1+a^0_{2\rho}C_2$ | $1+a^s_{2\rho}Q$ | $1+a^t_{2\rho}C_2$ | $1+a^T_{2\rho}C_2$ | $1+a^a_{2\rho}Q$ | $1+t^2+a^v_{2\rho}(3t^2-1)$ | (19),(20),(21),(22),(23),(24) |
| Kπ | $1+a^\parallel_{1K^*}C_1+a^\parallel_{2K^*}C_2$ | $1$ | $1$ | $1+a^\perp_{1K^*}C_1+a^\perp_{2K^*}C_2$ | $1$ | $1+t^2$ | (25),(26),(27),(28),(29),(30) |
| KK | $1+a^0_{2\phi}C_2$ | $1$ | $1$ | $1+a^T_{2\phi}C_2$ | $1$ | $1+t^2$ | (31),(32),(33),(34),(35),(36) |

The CQ names are `phi_{pipi,kpi,kk}_p_{0,s,t,trans,a,v}`; `trans` is used for uppercase $T$.
All scalar DAs are dimensionless; projector terms have mass dimension one.
The stored convention is $t=2z-1$. The explicit minus signs on $\phi^{s,a}$
make them identical at fixed $z$ to the previous positive-prefactor formulas using
$1-2z$; the even terms are unchanged. In particular, this rewrite alone changes
none of the ππ or KK scalar functions.

Kπ twist-2 follows the supplied file's `+a1*c1`, with $C_1=3(2z-1)$ and the
same numerical $a_1^{\parallel,\perp}$ values and errors. At the same field fraction,
this changes the odd term relative to the previous stored
$+3a_1(1-2z)$ model. It is an explicit model-convention update, not an algebraically
equivalent fixed-$a_1$ rewrite of that previous model. The parameter table alone
does not specify the polynomial sign; use it together with these expressions.

The paper discusses odd-moment signs when assigning $z$ to a different parton
(page 13). Current CQ field slots, fraction ownership and charge-channel metadata
remain in force. A change to the opposite endpoint substitutes the whole scalar
model once through the existing field binding; no additional runtime moment-sign
converter or polynomial-basis compensation is applied.

## 5. Parameters: main fit, not alternative fits

The default is **Table 1, PDF page 9**, in the paper's baseline global fit.
Tables 4 and 5 are separate fit variants and are not mixed into these records.
The values $0.39,-0.34,-0.13$ discussed on page 8 refer to another comparison fit,
not the main Table 1 ππ values.

| Pair | Paper parameter | CQ key | Central value ± quoted error |
| --- | --- | --- | --- |
| ππ | $a^0_{2\rho}$ | `a2_0` | $0.16\pm0.10$ |
| ππ | $a^s_{2\rho}$ | `a2_s` | $-0.11\pm0.14$ |
| ππ | $a^t_{2\rho}$ | `a2_t` | $-0.21\pm0.04$ |
| ππ | $N_{\pi\pi}$ | `n_pair` | $1.05\pm0.04$ |
| Kπ | $a^\parallel_{1K^*}$ | `a1_parallel` | $0.45\pm0.11$ |
| Kπ | $a^\parallel_{2K^*}$ | `a2_parallel` | $-0.75\pm0.08$ |
| Kπ | $a^\perp_{1K^*}$ | `a1_perp` | $0.61\pm0.21$ |
| Kπ | $a^\perp_{2K^*}$ | `a2_perp` | $0.45\pm0.06$ |
| Kπ | $N_{K\pi}$ | `n_pair` | $1.48\pm0.03$ |
| KK | $a^0_{2\phi}$ | `a2_0` | $-0.54\pm0.14$ |
| KK | $a^T_{2\phi}$ | `a2_trans` | $0.77\pm0.04$ |
| KK | $N_{KK}$ | `n_pair` | $1.22\pm0.03$ |

The transverse ππ moments are held fixed from Ref. [50], rather than fitted here
(page 5, below Eq. (36)):

$ a^T_{2\rho}=0.5\pm0.5,\quad a^a_{2\rho}=0.4\pm0.4,\quad a^v_{2\rho}=-0.5\pm0.5. $

Their CQ keys are `a2_trans`, `a2_a`, `a2_v`. All moments and $N_{\mathcal P}$ are dimensionless.
The scale field is null: the explicit 1 GeV statement next to Eq. (16) concerns the
single-pseudoscalar inputs and is not silently assigned to this table. No evolution is implemented.
The fitted parameters are correlated (Fig. 1, page 11); individual errors do not specify a
joint probability distribution. No numerical covariance matrix is reconstructed from the plot.

## 6. Time-like form factors, Eqs. (37)–(42)

`TWO_MESON_FORM_FACTORS_P.cq` stores the following formulas and their parameter provenance
as a separate JSON object. The `pipi_rho770_gs_test_package` profile evaluates the
registered charged-pion P-wave models at the supplied ω using the test package's active
`Fpipi` formula. It keeps the ρ(770) GS numerator and the denominator
`1+c_rho1450+c_rho1700+c_rho2254`. The profile stores the complex weights as magnitudes
and phases in radians, reads the width from the channel and applies the selected LCDA
`N_pair` once to each input.
The full ππ mixing model still requires its interference and excited-state inputs.

### Kπ and KK: relativistic Breit–Wigner

For $V=K^*,\phi$, the bare form factor is

$ F^\parallel_{K\pi(KK)}(s)=\frac{m_V^2}{m_V^2-s-i m_V\Gamma_V(s)}.\tag{37} $

$ \Gamma_V(s)=\Gamma_V\frac{m_V}{\sqrt s}\left[\frac{k(\sqrt s)}{k(m_V)}\right]^{2L_R+1},\quad L_R=1.\tag{38} $

$ k(\omega)=\frac{\sqrt{\lambda(\omega^2,m_{h_1}^2,m_{h_2}^2)}}{2\omega},\quad \lambda(a,b,c)=a^2+b^2+c^2-2(ab+ac+bc).\tag{39} $

Use the masses of the actual charge channel. Do not add an unmentioned barrier factor.
At $s=m_V^2$, the sign convention gives $F^\parallel=i m_V/\Gamma_V$.

### ππ: Gounaris–Sakurai with mixing and excitations

Equation (40) gives

$ F^\parallel_{\pi\pi}(s)=\left[GS_\rho(s)\frac{1+c_\omega BW_\omega(s)}{1+c_\omega}+\sum_j c_j GS_j(s)\right]\left(1+\sum_j c_j\right)^{-1},\tag{40} $

where $j=\rho'(1450),\rho''(1700),\rho'''(2254)$. The weights $c_\omega,c_j$,
excited-state inputs and the precise $BW_\omega$ prescription must be supplied consistently
with the cited line-shape references [49,53,54]. Their numerical values are not tabulated
in this paper's DA parameter table, so this library does not invent defaults.

$ GS(s,m,\Gamma)=\frac{m^2[1+d(m)\Gamma/m]}{m^2-s+f(s,m,\Gamma)-i m\Gamma(s,m,\Gamma)}.\tag{41} $

The functions in Eq. (42) are

$ \Gamma(s,m,\Gamma)=\Gamma\frac{s}{m^2}\left[\frac{\beta_\pi(s)}{\beta_\pi(m^2)}\right]^3,\quad \beta_\pi(s)=\sqrt{1-4m_\pi^2/s},\quad g(s)=\frac12\sqrt s\,\beta_\pi(s), $

$ d(m)=\frac3\pi\frac{m_\pi^2}{g^2(m^2)}\ln\frac{m+2g(m^2)}{2m_\pi}+\frac{m}{2\pi g(m^2)}-\frac{m_\pi^2m}{\pi g^3(m^2)}, $

$ f(s,m,\Gamma)=\frac{\Gamma m^2}{g^3(m^2)}\left\{g^2(s)[h(s)-h(m^2)]+(m^2-s)g^2(m^2)h'(m^2)\right\}, $

$ h(s)=\frac2\pi\frac{g(s)}{\sqrt s}\ln\frac{\sqrt s+2g(s)}{2m_\pi}.\tag{42} $

Here $h'$ differentiates with respect to $s$. For implementation, direct differentiation gives

$ h'(s)=h(s)[1/(8g^2(s))-1/(2s)]+1/(2\pi s). $

This derivative is a derived identity, not a separately printed source formula, and its
direct form applies above threshold; use a limit at threshold. The GS width in Eq. (42) and the RBW width
in Eq. (38) are transcribed separately and must not be interchanged.
The paper assumes, below Eq. (42),

$ F^\perp_{\mathcal P}(s)/F^\parallel_{\mathcal P}(s)\simeq f_V^T/f_V. $

Relevant inputs from Eqs. (50),(51), all in GeV:

| Vector | Pole width | $f_V$ | $f_V^T$ |
| --- | --- | --- | --- |
| ρ | 0.1496 | 0.216 | 0.184 |
| K* | 0.0473 | 0.217 | 0.185 |
| φ | 0.00425 | 0.215 | 0.186 |

The listed daughter masses are $m_{K^\pm}=0.494$, $m_{K^0}=0.498$,
$m_{\pi^\pm}=0.140$, $m_{\pi^0}=0.135$ GeV. The pole masses are not numerically
listed in Eq. (50); provide them explicitly from a documented input set rather than
silently borrowing the single-meson library. A pure-ρ truncation is an approximation,
not the full Eq. (40) form factor.

## 7. The additional P-wave normalization

The comparison in Sect. 2.3 is between a form-factor representation of the vector current
and vector-resonance production, propagation and decay. The P-wave part of Eq. (45) is

$ \langle P_1P_2|J_\mu|0\rangle_{P\text{-wave}}=\left[(p_1-p_2)_\mu-\frac{m_{P_1}^2-m_{P_2}^2}{s}p_\mu\right]F^{P_1P_2}_1(s). $

There is also a scalar $F_0$ term in the full Eq. (45); it is not a P-wave DA.
Combining resonance propagation, the coupling $g^{V\to P_1P_2}$ and the polarization
sum in Eqs. (46),(47) leads to the paper's matching condition

$ \frac{g^{V\to P_1P_2}}{m_V^2-s-i m_V\Gamma_V(s)}f_Vm_V=N_{\mathcal P}F^{P_1P_2}_1(s).\tag{48} $

The rough estimates in Eq. (49) are 1.00, 1.40, 1.20 for ππ, Kπ, KK, respectively;
the fitted values used here are instead 1.05, 1.48, 1.22 from Table 1.

**Storage convention:** the CQ projectors and scalar expressions use the bare
normalizations of Eqs. (17)–(36), with the polynomial/model convention stated in
section 4. `n_pair` is stored with the numerical inputs but not multiplied internally.
The vector-current matching in Eq. (48) requires the correction once at amplitude level.
For a uniform pair-strength implementation, one may define effective form factors
$\widehat F^{\parallel,\perp}=N_{\mathcal P}F^{\parallel,\perp}$ and supply them to the scalar
library, or multiply the complete pair projector by $N_{\mathcal P}$ externally, but not both.
Applying the same factor to every tensor/transverse component is an explicit implementation
choice using the retained $F^\perp/F^\parallel$ relation; Eq. (48) itself derives the vector-current
matching and does not separately derive a tensor-current relation.
For two pair projectors, this convention yields one factor per pair, not one per DA term
in addition to a second overall factor. A rate then scales with the squared amplitude factors.

## 8. Reading the scalar file with the current real-valued evaluator

The repository evaluator returns real floats. To preserve complex strong phases without
changing its API, `f_parallel` and `f_perp` are **external coordinates**, not fitted parameters.
Evaluate the real components and imaginary components separately, using the same $z,s$.
The polynomial expressions are linear in these inputs, so recombination is exact.
`omega` does not appear in the scalar evaluator because its dependence is supplied through $F(s)$.

```python
from tools.numeric_evaluate.nlcda import load, ScalarModel

records = load('library/lcda/NLCDA_2M_P.cq')
model = ScalarModel(records['kpi_P_L'])

def scalar_da(symbol, z, f_parallel, f_perp):
    if not 0 < z < 1:
        raise ValueError('Expected 0 < z < 1')
    real = model.evaluate(symbol, z=z,
                          f_parallel=f_parallel.real, f_perp=f_perp.real)
    imag = model.evaluate(symbol, z=z,
                          f_parallel=f_parallel.imag, f_perp=f_perp.imag)
    return complex(real, imag)

# Supply physical complex form factors from a separately specified line-shape model.
# For the uniform pair-strength convention, multiply each bare form factor by
# model.parameter('n_pair') once before calling scalar_da.
```

The example uses a caller-side $z$ check because the generic evaluator does not enforce
this new coordinate's domain. Use the physical ζ interval and threshold condition above
when binding projectors. Do not use $|F|$ in place of $F$: it discards the strong phase.

Useful algebraic checks (derived from the displayed formulas) are
$\int_0^1\phi^0 dz=F^\parallel/(2\sqrt{2N_c})$,
$\int_0^1\phi^T dz=F^\perp/(2\sqrt{2N_c})$,
and $\int_0^1\phi^s dz=\int_0^1\phi^a dz=0$ for the retained shapes.
The longitudinal tensor term remains finite at $\zeta=1/2$ after the cancellation used in CQ.

## 9. Scope and source coverage

Core formulas were checked against rendered PDF pages 2–6 and 9, including signs,
normalization denominators, angular factors and the complete Table 1 parameter block.
This reference reproduces the DA-related content of Eqs. (17)–(42), the matching result (48),
and relevant kinematic and numerical inputs. Eqs. (43)–(47) are summarized only to explain
(48); the B-to-bachelor form factors are not part of this DA library.
Single-meson Eqs. (11)–(16), decay rates, fitted-channel tables and predictions are outside
this focused task. Alternative fits and their extra twist-3 Kπ terms are intentionally not
merged into the baseline model. The covariance plot is described, not digitized.

The supplied PDF has no separate derivation appendix. Nonresonant, S-wave, D-wave,
higher-twist and higher-Fock contributions are not supplied here. The present files
validate as library data, but phase-space integration, line shapes, epsilon-matrix binding,
charge/flavor factors and the multi-body hard kernel still belong to the consuming task.
