# Universal data-driven material equations of state

The active thermodynamics equations belong to `derivean::simulation::thermodynamics` and operate strictly in SI binary64 units over `0–20,000 K` and `0 Pa–1,000 GPa` (including `0 Pa` vacuum surfaces). All planetary solvers evaluate materials through uniform table-driven laws with zero material-specific code branches.

## Component contract

Each material is defined by one compile-time row of [`MaterialEquationOfState`](../@simulation/src/thermodynamics/schema/MaterialEquationOfState.hpp) bound to a stable key in [`ComponentKeys.hpp`](../@simulation/src/thermodynamics/constant/ComponentKeys.hpp) and conserved chemical family (`metallicChemicalFamily = 1`, `silicateChemicalFamily = 2`, `volatileChemicalFamily = 3`, `hydrousChemicalFamily = 4`). Adding a new material adds one table entry and registers it in [`defaultMaterialEquationsOfState`](../@simulation/src/thermodynamics/constant/MaterialEquationsOfState.hpp) and [`defaultComponentLaws`](../@simulation/src/thermodynamics/fn/ComponentLaws.hpp).

### Active 7-species catalog

| Species | Key | Family | Table owner | $\rho_0$ [kg/m³] | $c_p$ [J/(kg·K)] | $L$ [kJ/kg] | $T_s(0)$ / $T_l(0)$ [K] |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Metallic iron | `ironComponent = 2` | Metallic | [`MaterialEquationsOfState.hpp`](../@simulation/src/thermodynamics/constant/MaterialEquationsOfState.hpp) | 7,874 | 650 | 247 | 1,811 / 1,861 |
| Mantle peridotite (`forsteriteComponent`) | `forsteriteComponent = 3` | Silicate | [`MaterialEquationsOfState.hpp`](../@simulation/src/thermodynamics/constant/MaterialEquationsOfState.hpp) | 3,300 | 1,200 | 450 | 1,370 / 2,000 |
| Mafic basalt | `basaltComponent = 4` | Silicate | [`CrustalSilicateEquationsOfState.hpp`](../@simulation/src/thermodynamics/constant/CrustalSilicateEquationsOfState.hpp) | 2,950 | 1,250 | 550 | 1,320 / 1,520 |
| Differentiated felsic | `felsicComponent = 5` | Silicate | [`CrustalSilicateEquationsOfState.hpp`](../@simulation/src/thermodynamics/constant/CrustalSilicateEquationsOfState.hpp) | 2,680 | 1,250 | 500 | 1,120 / 1,320 |
| High-pressure eclogite | `eclogiteComponent = 6` | Silicate | [`CrustalSilicateEquationsOfState.hpp`](../@simulation/src/thermodynamics/constant/CrustalSilicateEquationsOfState.hpp) | 3,480 | 1,250 | 550 | 1,380 / 1,600 |
| Elemental sulfur | `sulfurComponent = 7` | Volatile | [`CrustalMaterialEquationsOfState.hpp`](../@simulation/src/thermodynamics/constant/CrustalMaterialEquationsOfState.hpp) | 2,070 | 710 | 53.8 | 388.36 / 440.0 |
| Condensed water / Ice Ih | `waterComponent = 8` | Hydrous | [`HydrousMaterialEquationOfState.hpp`](../@simulation/src/thermodynamics/constant/HydrousMaterialEquationOfState.hpp) | 916.7 | 4,184 | 333.5 | 273.15 / 293.15 |

Each row also carries Murnaghan compressibility ($K_0$, $K'_0$), thermal expansion ($\alpha_0$), melting expansion ($\delta_{\text{melt}}$, including `-0.083` for Ice Ih so solid ice floats on liquid water at 1 bar), thermal conductivity, radiative emissivity and Bond albedo, Bulk Silicate Earth radiogenic isotope decay parameters ([`RadiogenicIsotope.hpp`](../@simulation/src/thermodynamics/schema/RadiogenicIsotope.hpp)), Arrhenius/Karato–Wu creep and liquid viscosity, Byerlee friction/cohesion, optical matte albedo, and petrologic/metamorphic reaction metadata.

## Inline evaluation laws

All hot-path thermodynamic evaluations live as pure inline functions in [`MaterialEvaluation.hpp`](../@simulation/src/thermodynamics/fn/MaterialEvaluation.hpp), [`HydrousSolidusDepression.hpp`](../@simulation/src/thermodynamics/fn/HydrousSolidusDepression.hpp), and SIMD batch helpers in [`HighwayMathBatch.hpp`](../@simulation/src/thermodynamics/fn/HighwayMathBatch.hpp):

- **Simon–Glatzel melting curves** ([`SimonGlatzelCurve.hpp`](../@simulation/src/thermodynamics/schema/SimonGlatzelCurve.hpp); [Simon & Glatzel, 1929](credits.md#universal-multi-material-equation-of-state)):
  $$T_s(P) = T_{s0}\left(1 + \frac{P}{P_{s,\text{scale}}}\right)^{e_s}, \qquad T_l(P) = \max\!\left(T_{l0}\left(1 + \frac{P}{P_{l,\text{scale}}}\right)^{e_l},\; T_s(P) + \Delta T_{\text{band}}\right)$$
  yielding a smooth continuous liquid mass fraction $f(T, P) = \operatorname{clamp}((T - T_s(P)) / (T_l(P) - T_s(P)), 0, 1)$.
- **Specific internal energy:**
  $$u(T, f) = c_p T + L f$$
  with ground state $u(0\text{ K}, 0) = 0$ and piecewise-linear inversion in column enthalpy routines ([`ColumnEnthalpy.hpp`](../@simulation/src/planet-columns/fn/ColumnEnthalpy.hpp)).
- **Gibbs-derived Murnaghan density with Anderson–Grüneisen thermal expansion** ([Murnaghan, 1944](credits.md#universal-multi-material-equation-of-state)):
  $$c(P) = \left(1 + \frac{K'_0 P}{K_0}\right)^{-1/K'_0}, \qquad v(P, T, f) = \frac{\exp(\delta_{\text{melt,eff}}(P)\, f)\, c(P) + \alpha_0 (T - T_0)\, c(P)^2}{\rho_0}, \qquad \rho = \frac{1}{v}$$
  where negative low-pressure melting contraction ($\delta_{\text{melt}} < 0$, e.g. Ice Ih) attenuates as $\delta_{\text{melt}} c(P)^2$ to preserve mechanical stability across high pressures while giving `-8.3%` volume contraction at 1 bar. The analytical integral `thermalExpansionPressureIntegralPascals` of $c(P)^2$ makes $(v, s)$ exact Maxwell conjugates.
- **Hydrous solidus depression** ([`HydrousSolidusDepression.hpp`](../@simulation/src/thermodynamics/fn/HydrousSolidusDepression.hpp); Katz, Spiegelman & Langmuir 2003, Grove et al. 2006): evaluates monotonic solidus depression $\Delta T_{\text{H}_2\text{O}}$ from melt or bulk water content. Unpressurized calls (`pressureGigaPascals <= 0`) apply a `380 K` ceiling, whereas pressurized calls (`pressureGigaPascals > 0`) cap dissolved melt water via Katz et al. Eq. (17) saturation $X_{\text{sat}}(P) = 12 P^{0.60} + P$ without a fixed `380 K` cap.
- **Bolide species catalog resolution** ([`ComponentLaws.hpp`](../@simulation/src/thermodynamics/fn/ComponentLaws.hpp), [`ComponentLaw.hpp`](../@simulation/src/thermodynamics/schema/ComponentLaw.hpp)): `defaultComponentLaws()` exposes the 7-species catalog to `crustalImpacts::resolveBolideSpeciesCatalog` so projectile properties derive purely from EOS rows.
