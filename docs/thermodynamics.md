# Universal multi-material equation of state

The [public thermodynamics functions](../@simulation/src/thermodynamics/fn/Mixture.hpp) belong to
`derivean::simulation::thermodynamics` and operate strictly in SI binary64 units over
`0–20,000 K` (covering cold crust through `12,000+ K` magma oceans) and `0 Pa–1,000 GPa`
(including vacuum surfaces with zero low-pressure failure).

## Data-driven material parameters

Each material is defined by one row of
[`MaterialEquationOfState`](../@simulation/src/thermodynamics/schema/MaterialEquationOfState.hpp) in
[`MaterialEquationsOfState.hpp`](../@simulation/src/thermodynamics/constant/MaterialEquationsOfState.hpp),
bound by its stable key in
[`ComponentKeys.hpp`](../@simulation/src/thermodynamics/constant/ComponentKeys.hpp). Adding a new
material (basalt, granite, water/ice/steam, air, soil) adds one table row and a
`makeMaterialComponentLaw<equation>()` entry.

- **Melting curves** ([Simon & Glatzel, 1929](credits.md#universal-multi-material-equation-of-state)):
  $T_s(P) = T_{s0}(1 + P / P_{s,\text{scale}})^{e_s}$ and monotonic liquidus $T_l(P) > T_s(P)$,
  giving a smooth continuous liquid mass fraction
  $f(T, P) = \operatorname{clamp}((T - T_s(P)) / (T_l(P) - T_s(P)), 0, 1)$.
  - Iron (`ironComponent = 2`): $T_s(P) = 1811(1 + P / 25\text{ GPa})^{0.42}$, $T_l(P) = T_s(P) + 50\text{ K}$,
    $c = 650\text{ J/(kg K)}$, $L = 2.47 \times 10^5\text{ J/kg}$, $\rho_0 = 7874\text{ kg/m}^3$,
    $K_0 = 165\text{ GPa}$, $K'_0 = 5.0$, $\alpha = 3.5 \times 10^{-5}\text{ K}^{-1}$, $\delta_{\text{melt}} = 0.03$.
  - Silicate (`forsteriteComponent = 3`): $T_s(P) = 1400(1 + P / 14\text{ GPa})^{0.46}$,
    $T_l(P) = 2000(1 + P / 22\text{ GPa})^{0.44}$, $c = 1200\text{ J/(kg K)}$,
    $L = 4.5 \times 10^5\text{ J/kg}$, $\rho_0 = 3300\text{ kg/m}^3$, $K_0 = 130\text{ GPa}$,
    $K'_0 = 4.2$, $\alpha = 3.0 \times 10^{-5}\text{ K}^{-1}$, $\delta_{\text{melt}} = 0.08$.
- **Specific internal energy:** $u(T, P) = c T + L f(T, P)$ with ground state $u(0\text{ K}, P) = 0$.
- **Compressible density** ([Murnaghan, 1944](credits.md#universal-multi-material-equation-of-state)):
  $\rho(P, T, f) = \rho_0 (1 + K'_0 P / K_0)^{1/K'_0} \exp(-\alpha (T - 300\text{ K}) - \delta_{\text{melt}} f)$,
  strictly positive and monotonic in pressure and temperature everywhere.
- **Specific entropy:**
  $s(T, P, f) = c \ln(\max(T, 1.0) / 300.0) + L f / (0.5 (T_s(P) + T_l(P)))$,
  strictly increasing for $T \ge 1\text{ K}$.

## Mixture evaluation and inversion

Immiscible positive-mass components share common pressure and temperature with additive volumes,
energies, and entropies ([Benjelloun, 2026](credits.md#equilibrium-of-condensed-mixtures)):

1. **`evaluateAtPressureAndTemperature`** validates bounds and optional `PhaseConstraints` and
   evaluates all active components in ascending key order in O(n).
2. **`recoverFromVolumeAndEnergy`** evaluates exact piecewise-linear $T(P, U)$ over the sorted
   solidus/liquidus breakpoints in [EnergyTemperature.cpp](../@simulation/src/thermodynamics/fn/EnergyTemperature.cpp)
   with zero root-finding iterations. If the uncompressed volume $V(0) \le V_{\text{target}}$, it
   returns a relaxed $0\text{ Pa}$ state cleanly while preserving exact input volume, internal energy,
   and bulk density $M / V_{\text{target}}$. Otherwise it solves $V(P) = V_{\text{target}}$ with an
   analytical Murnaghan initial estimate and [Brent (1971)](credits.md#equilibrium-of-condensed-mixtures)
   safeguarded root finding in [RecoverVolumeEnergy.cpp](../@simulation/src/thermodynamics/fn/RecoverVolumeEnergy.cpp).
3. **`evaluateAtPressureAndEntropy`** solves $s(T, P) = s^*$ analytically outside melting bands and
   with safeguarded Newton-Raphson inside the active melting interval in
   [Isentrope.cpp](../@simulation/src/thermodynamics/fn/Isentrope.cpp).
