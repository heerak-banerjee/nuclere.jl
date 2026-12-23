# Form Factors

## CEνNS: choose the quantity entering the rate

The [Hoferichter, Menéndez and Schwenk analysis](https://doi.org/10.1103/PhysRevD.102.074018)
defines the multipoles, currents and normalization used here. The package
does not supply a flux, detector response or complete event-rate calculation.

| Model | Nuclear and hadronic inputs | Alternative source | Downstream use |
|:--|:--|:--|:--|
| [Weak](generated/WeakFormFactor.md) | coherent M and spin-orbit Φ″; radii, magnetic moments, `Qwp,Qwn` | `WeakChargeSM` or `WeakChargeDirect` | normalized amplitude; restore the total weak charge before squaring |
| [Charge](generated/ChargeFormFactor.md) | electric and spin-orbit currents, `r2Ep` (Eqs. 43–44) | `ChargeFormFactor.ProtonRadius()` | normalized electromagnetic amplitude for electron scattering and charge-radius checks |
| [Axial](generated/AxialFormFactor.md) | transverse Σ′ multipoles, `gA_p,gA_n` (Eqs. 63, 68) | `AxialChargeSM()` or `AxialChargeDirect()` | quadratic spin term including ``8\pi/(2J+1)`` |
| [Scalar](generated/ScalarFormFactor.md) | M, pion and binding responses; `fp,fn,fpi,fpi_theta` (Eqs. 100–101) | `ScalarChargeDirect()` | combine the signed amplitude before taking its modulus squared |
| [Tensor](generated/TensorFormFactor.md) | Σ′ or Σ″, `gT_p,gT_n` (Eqs. 106–108) | `TensorChargeDirect()` | quadratic transverse or longitudinal term; apply separate recoil weights |

```@example cevns
using Nuclere
q2 = [0., 0.05, 0.1]
charge = ChargeFormFactor.configure("133Cs"; matchmaker=ChargeFormFactor.ProtonRadius())
axial = AxialFormFactor.configure("129Xe"; matchmaker=AxialChargeSM())
scalar = ScalarFormFactor.configure("129Xe"; matchmaker=ScalarChargeDirect())
tensor = TensorFormFactor.configure("129Xe", :longitudinal; matchmaker=TensorChargeDirect())
(charge.method(q2)((rp=0.84,)), axial.method(q2)((;)),
 scalar.method(q2)((CSu=1.,)), tensor.method(q2)((CTu=1.,)))
```

![Xenon scalar matching comparison](generated/Tutorial_CEvNS_Scalar-1.png)

**Spin.** [SpinFactors](generated/SpinFactors.md) forms ``S_{00}, S_{01}, S_{11}``
from signed amplitudes. Define ``g_{0,1}=(g_p\pm g_n)/2``. The contraction
is ``g_0^2 S_{00}+g_0g_1 S_{01}+g_1^2 S_{11}``. Tensor channels multiply it
by ``16\pi/(2J+1)`` and ``64\pi/(2J+1)`` respectively. Do not square
these results again. Spin-zero targets cannot supply a nonzero axial channel.

**Scalar.** The pion combination is ``(f_\pi+2f_\pi^\theta)F_\pi+
f_\pi^\theta F_b``. If the required fits are absent the full configuration
fails. For an explicitly one-body calculation, pass `include_two_body=false`
to both the configuration and matcher. The shared light fractions enter
the [Dent convention](https://doi.org/10.1103/PhysRevD.92.063515) with
``m_N/m_q`` and the mass-weighted CEνNS convention with ``m_N``.

## WIMP: choose the level of contraction

```@raw html
<div class="nu-flow">
<div><b>W</b>Target and q² only</div>
<div><b>F</b>W + spin, mass, velocity and operator basis</div>
<div><b>c†Fc</b>F + direct or matched coefficients</div>
</div>
```

In the [Fitzpatrick](https://doi.org/10.1088/1475-7516/2013/02/004)
and [Anand](https://doi.org/10.1103/PhysRevC.89.065501) factorization,
Wilson coefficients belong to particle responses R, never to nuclear W.
F collects the coefficient-independent bilinears. Proton precedes neutron
for each operator; the off-diagonal blocks carry interference.

```@example wimp
using Nuclere
N = WIMPNREFTFormFactors
settings = (m_chi=50., v_rel=0.002, operators=(1,3))
t = 0.02
W = WIMPNuclearTensors.w_tensors_at_q2("129Xe", t)
kernel = N.configure("129Xe"; settings...)
amplitude = N.configure_amplitude("129Xe"; settings...)
c = (c1_p=1., c3_n=0.2)
z = N.couplings_to_vector(c, settings.operators)
F = kernel.method(t)((;))
@assert amplitude.method(t)(c) ≈ real(z' * F * z)
(W.M, size(F), N.coupling_order(settings.operators), amplitude.method(t)(c))
```

![Operator responses for xenon](generated/WIMP_NREFT_Xe-1.png)

`prescription=:auto` uses the Anand density table or, if absent, warns
and selects [Hoferichter fits](https://doi.org/10.1103/PhysRevD.99.055031)
for the entire target. Choose `:fitzpatrick` or `:hoferichter` explicitly
for strict selection. Check `N.available_operators` first. Missing required
channels fail configuration; no individual channel comes from a second family.

For quark-level inputs pass an [indexed matcher](matching.md) to
`configure_amplitude`. For spin one, O17, O18 and O10–O18 interference
use [Catena et al., Eq. 4.7](https://arxiv.org/abs/1907.02910).
Masses are in GeV and speeds in units of c. Require
``|\mathbf q| \le 2\mu_{\chi T}v`` in compatible units.
Unphysical numerical draws warn and return `missing` (a missing slice
for F); reject these draws rather than treating them as zeros.
