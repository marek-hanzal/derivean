# Two-layer planetary atmosphere contract

This document defines the authoritative GPU physical and memory contract for the two-layer dry planetary atmosphere on the SCVT sphere ([#380](https://github.com/marek-hanzal/derivean/issues/380), [#383](https://github.com/marek-hanzal/derivean/issues/383)). It complements the [architecture overview](architecture.md) and [world authority contract](world-authority.md#volcanic-carriers-and-atmospheric-contract).

## Vertical structure and scope

Each SCVT Voronoi cell (~40,962 cells on the default Earth-like globe) carries a two-layer dry hydrostatic gaseous column (Vallis 2017, §3.3):

- **Lower layer (Layer 1 — planetary boundary layer / lower troposphere):** directly exchanges longwave radiation and bulk aerodynamic sensible heat with the surface (`bedrockElevation + fluidDepth`), experiences surface friction and topography in `#384`, and receives conservative surface outgassing (`#102`, `#18`).
- **Upper layer (Layer 2 — upper troposphere / stratosphere):** exchanges longwave radiation with the lower layer and deep space, exchanges convective enthalpy with the lower layer via dry adiabatic convective adjustment, and carries the upper circulation branch in `#384` and slow stratospheric aerosol in `#385`.

**Scope boundary:** `#380` / `#383` cover a dry, single-component ideal gas with two-stream grey radiative balance, bulk sensible heat, conservative dry convective adjustment, and a conservative outgassing source channel. Water vapor, latent phase condensation, clouds, and precipitation belong to `#102` / `#250`; 2-layer wind dynamics belong to `#384`; conservative tracer advection belongs to `#385`; atmospheric rendering, meteorological overlays, and wind audio belong to `#295`, `#254`, and `#266`.

## Authoritative GPU state layout and VRAM budget

Per-cell atmospheric state lives in a separate 16-byte-aligned `112 B` (`7 × float4`) storage buffer `GpuPlanetAtmosphereCellState` ([GpuPlanetAtmosphereCellState.hpp](../@engine/src/gpu/type/GpuPlanetAtmosphereCellState.hpp)), triple-buffered in lockstep with `GpuPlanetCellState` (112 B) and `GpuPlanetMantleLayerState` (96 B) via `activePlanetBufferIndex` and `protectedPreRecordPlanetBufferIndex`. At 40,962 cells, three GPU slots occupy **13,763,232 B (13.13 MiB)** of VRAM without enlarging `GpuPlanetCellState`.

| Offset | `float4` group | Fields and SI units |
| ---: | --- | --- |
| 0 | `layerColumnMassDoubleSingle` | `lowerLayerMassKilogramsPerSquareMeter{High,Low}`, `upperLayerMassKilogramsPerSquareMeter{High,Low}` (`kg/m²`, 48-bit) |
| 16 | `lowerLayerMomentumAndTemperature` | `lowerLayerMomentumComponent{X,Y,Z}` (`kg/(m·s)`), `lowerLayerTemperatureKelvin` (`K`) |
| 32 | `upperLayerMomentumAndTemperature` | `upperLayerMomentumComponent{X,Y,Z}` (`kg/(m·s)`), `upperLayerTemperatureKelvin` (`K`) |
| 48 | `layerEnthalpyDoubleSingle` | `lowerLayerEnthalpyJoulesPerSquareMeter{High,Low}`, `upperLayerEnthalpyJoulesPerSquareMeter{High,Low}` (`J/m²`, 48-bit; $E_k = m_k c_p T_k$) |
| 64 | `cumulativeTopOfAtmosphereRadiativeLedger` | `cumulativeTopOfAtmosphereRadiatedJoulesPerSquareMeter{High,Low}`, `cumulativeTopOfAtmosphereAbsorbedSolarJoulesPerSquareMeter{High,Low}` (`J/m²`, 48-bit) |
| 80 | `outgassingSourceAndInstantaneousFluxes` | `pendingOutgassingMassKilogramsPerSquareMeter` (`kg/m²`), `pendingOutgassingEnthalpyJoulesPerSquareMeter` (`J/m²`), `topOfAtmosphereOutgoingLongwaveFluxWattsPerSquareMeter` (`W/m²`), `surfaceSensibleHeatFluxWattsPerSquareMeter` (`W/m²`) |
| 96 | `cumulativeOutgassedLedger` | `cumulativeOutgassedMassKilogramsPerSquareMeter{High,Low}` (`kg/m²`, 48-bit), `cumulativeOutgassedEnthalpyJoulesPerSquareMeter{High,Low}` (`J/m²`, 48-bit) |

### Compute bindings and shared uniform buffer

- `PlanetContinuumCellUpdate.comp.slang`: binds `planetAtmosphereCellStatesInput` at `t7, space0` (8th readonly slot), `planetAtmosphereCellStatesOutput` at `u2, space1`, and `PlanetAtmosphereUniforms` at `b1, space2`.
- `PlanetRadiativeJump.comp.slang`: binds `planetAtmosphereCellStatesInput` at `t6, space0`, `planetAtmosphereCellStatesOutput` at `u2, space1`, and `PlanetAtmosphereUniforms` at `b1, space2`.
- `PlanetAtmosphereUniforms` (`64 B`, `4 × float4`, shared across both shaders):
  1. `atmosphereFlagsAndThermodynamics`: `(atmosphereEnabledFlag, specificHeatCapacityJoulesPerKilogramKelvin, specificGasConstantJoulesPerKilogramKelvin, poissonExponent)`
  2. `atmosphereOpticalParameters`: `(longwaveMassAbsorptionCoefficient, shortwaveMassAbsorptionCoefficient, sensibleHeatTransferCoefficient, minimumSurfaceWindSpeedMetersPerSecond)`
  3. `atmosphereConvectionAndBounds`: `(dryConvectiveAdjustmentEnabledFlag, convectiveAdjustmentTimescaleSeconds, minimumAtmosphereTemperatureKelvin, maximumAtmosphereTemperatureKelvin)`
  4. `atmosphereGravityAndReserved`: `(surfaceGravityMetersPerSecondSquared, 0, 0, 0)`

Because the per-cell outgassing channel lives inside `GpuPlanetAtmosphereCellState`, `#102` and `#18` require zero additional read-only compute buffer slots.

## Physical equations

All parameters are configured without abbreviations in [PlanetAtmosphereConfiguration.hpp](../@simulation/src/planet/type/PlanetAtmosphereConfiguration.hpp), gated by `PlanetPhysicsToggles::enablePlanetaryAtmosphere` (default `false`), with $R_d = R^* / M$ (`universalGasConstantJoulesPerMoleKelvin = 8.31446261815324 J/(mol·K)`) and $\kappa = R_d / c_p$.

### 1. Mass-proportional optical depths and exact vacuum limit

With reference column mass $m_{\text{ref}} = p_{\text{ref}} / g$, the mass absorption coefficients are $\kappa_{\text{LW,flux}} = D_{\text{LW}} \tau_{\text{LW}} / m_{\text{ref}}$ and $\kappa_{\text{SW}} = \tau_{\text{SW}} / m_{\text{ref}}$. For each layer $k \in \{1, 2\}$:
$$\tau_{\text{LW},k} = \kappa_{\text{LW,flux}} m_k, \qquad \mathcal{T}_{\text{LW},k} = e^{-\tau_{\text{LW},k}}, \qquad \varepsilon_k = -\operatorname{expm1}(-\tau_{\text{LW},k})$$
$$\tau_{\text{SW},k} = \kappa_{\text{SW}} m_k, \qquad \mathcal{T}_{\text{SW},k} = e^{-\tau_{\text{SW},k}}, \qquad a_{\text{SW},k} = -\operatorname{expm1}(-\tau_{\text{SW},k})$$

When `enablePlanetaryAtmosphere == false`, or when $m_1 + m_2 = 0$ and no pending outgassing exists, both shaders execute the exact untouched vacuum radiative path (`PhaseCoupledRadiativeBalance.slang`), leaving `GpuPlanetAtmosphereCellState` radiative ledgers zero.

### 2. Two-stream grey shortwave and longwave exchange (Pierrehumbert 2010)

For incident top-of-atmosphere solar irradiance $S_{\text{inc}} \ge 0$ and surface albedo $\alpha_s \in [0, 1]$, downward transmission and the upward surface-reflected pass yield:
$$F_{\text{SW},\downarrow,12} = \mathcal{T}_{\text{SW},2} S_{\text{inc}}, \qquad F_{\text{SW},\downarrow,s} = \mathcal{T}_{\text{SW},1} F_{\text{SW},\downarrow,12}, \qquad F_{\text{SW},\uparrow,s} = \alpha_s F_{\text{SW},\downarrow,s}$$
$$S_s = (1 - \alpha_s) F_{\text{SW},\downarrow,s}, \qquad S_1 = a_{\text{SW},1}(F_{\text{SW},\downarrow,12} + F_{\text{SW},\uparrow,s}), \qquad S_2 = a_{\text{SW},2}(S_{\text{inc}} + \mathcal{T}_{\text{SW},1} F_{\text{SW},\uparrow,s})$$
with exact shortwave conservation $S_s + S_1 + S_2 + \mathcal{T}_{\text{SW},2} \mathcal{T}_{\text{SW},1} F_{\text{SW},\uparrow,s} \equiv S_{\text{inc}}$.

For longwave radiation with Kirchhoff surface reflection and background-anomaly emission $\Delta B_x = \sigma(T_x - T_{\text{space}})(T_x + T_{\text{space}})(T_x^2 + T_{\text{space}}^2)$ (Sterbenz 1974; Higham 2002):
$$\Delta F_{\downarrow,12} = \varepsilon_2 \Delta B_2, \qquad \Delta F_{\downarrow,s} = \mathcal{T}_{\text{LW},1} \Delta F_{\downarrow,12} + \varepsilon_1 \Delta B_1$$
$$\Delta F_{\uparrow,s} = \varepsilon_s \Delta B_s + (1 - \varepsilon_s) \Delta F_{\downarrow,s}, \qquad \Delta F_{\uparrow,12} = \mathcal{T}_{\text{LW},1} \Delta F_{\uparrow,s} + \varepsilon_1 \Delta B_1$$
$$F_{\text{OLR,net,TOA}} = \Delta F_{\uparrow,\text{TOA}} = \mathcal{T}_{\text{LW},2} \Delta F_{\uparrow,12} + \varepsilon_2 \Delta B_2$$
$$Q_{\text{LW},s} = \varepsilon_s (\Delta F_{\downarrow,s} - \Delta B_s), \qquad Q_{\text{LW},1} = \varepsilon_1 (\Delta F_{\uparrow,s} + \Delta F_{\downarrow,12} - 2 \Delta B_1), \qquad Q_{\text{LW},2} = \varepsilon_2 (\Delta F_{\uparrow,12} - 2 \Delta B_2)$$
satisfying exact telescoping conservation $Q_{\text{LW},s} + Q_{\text{LW},1} + Q_{\text{LW},2} \equiv -F_{\text{OLR,net,TOA}}$, exact Second-Law isothermal equilibrium at $T_s = T_1 = T_2 = T_{\text{space}}$, and exact vacuum reduction $F_{\text{OLR,net,TOA}} = \varepsilon_s \sigma (T_s^4 - T_{\text{space}}^4)$ when $\varepsilon_1 = \varepsilon_2 = 0$.

At pure radiative equilibrium ($C_H = 0$, $S_{\text{abs}} = S_s + S_1 + S_2$, Pierrehumbert 2010 Ch. 3–4):
$$\Delta B_2 = \frac{S_{\text{abs}}}{2 - \varepsilon_2} + \frac{1 - \varepsilon_2}{\varepsilon_2(2 - \varepsilon_2)} S_2, \qquad \Delta F_{\downarrow,12} = \varepsilon_2 \Delta B_2$$
$$\Delta B_1 = \Delta F_{\downarrow,12} + \frac{S_s + S_1}{2 - \varepsilon_1} + \frac{1 - \varepsilon_1}{\varepsilon_1(2 - \varepsilon_1)} S_1, \qquad \Delta B_s = \Delta F_{\downarrow,12} + \frac{\varepsilon_1 S_s + S_1}{2 - \varepsilon_1} + \frac{S_s}{\varepsilon_s}$$

### 3. Bulk aerodynamic sensible heat (Garratt 1992)

For $m_1 > 0$, near-surface air density is $\rho_{\text{air},s} = (m_1 + m_2) g / (R_d \max(T_1, T_{\min}, 1\ \text{K}))$, effective wind speed is $U_{\text{eff}} = \sqrt{|\mathbf{P}_1 / m_1|^2 + U_{\min}^2}$, and conductance is $k_H = \rho_{\text{air},s} c_p C_H U_{\text{eff}}$. Upward surface-to-lower sensible heat flux is $F_{\text{SH}} = k_H (T_s - T_1)$, transferring equal and opposite 48-bit energy ($\Delta E_s + \Delta E_1 = 0$) using 12×12-bit Dekker/Veltkamp splitting between surface depth-enthalpy (`m·K`) and atmospheric enthalpy (`J/m²`).

### 4. Conservative dry adiabatic convective adjustment (Pierrehumbert 2010)

With hydrostatic layer midpoints $p_1 = (m_2 + \tfrac{1}{2}m_1)g$ and $p_2 = \tfrac{1}{2}m_2 g$, the Exner pressure ratio is $\Pi_{21} = (p_2 / p_1)^\kappa = (m_2 / (m_1 + 2 m_2))^\kappa$. Adjustment triggers strictly one-sided when $m_1 > 0, m_2 > 0$ and $\Pi_{21} T_1 > T_2$ ($\theta_1 > \theta_2$), toward the enthalpy-conserving neutral state:
$$T_1^* = \frac{m_1 T_1 + m_2 T_2}{m_1 + m_2 \Pi_{21}}, \qquad T_2^* = \Pi_{21} T_1^*, \qquad \Delta E_{1 \to 2}^{\text{eq}} = c_p \frac{m_1 m_2 (\Pi_{21} T_1 - T_2)}{m_1 + m_2 \Pi_{21}}$$
with exact paired 48-bit updates $\Delta E_1 = -\Delta E_{1 \to 2}$ and $\Delta E_2 = +\Delta E_{1 \to 2}$.

### 5. Coupled integration, outgassing, and 48-bit closure

- **Outgassing consumption:** Positive `pendingOutgassingMassKilogramsPerSquareMeter` and `pendingOutgassingEnthalpyJoulesPerSquareMeter` are added conservatively to the lower layer (`m_1`, `E_1`), booked identically into the 48-bit cumulative outgassed ledgers, and cleared to zero on the same step before radiative-convective evolution.
- **Coupled live & geological macro-step:** Both `PlanetContinuumCellUpdate` and `PlanetRadiativeJump` advance the coupled 3-reservoir system $(E_s, E_1, E_2)$ using an unconditionally stable implicit $3 \times 3$ Backward Euler Newton step (with adaptive substeps on large geological jumps in `PlanetRadiativeJump` to resolve radiative-convective equilibrium and phase transitions without stepping wind dynamics across millennia), and exact closed-form exponential transfer when radiation is disabled.
- **7-term global energy and mass closure:**
  $$M_{\text{atmosphere}} - M_{\text{outgassed}} \equiv M_{\text{atmosphere},0}$$
  $$E_{\text{surface}} + E_{\text{mantle}} + E_{\text{atmosphere,lower}} + E_{\text{atmosphere,upper}} + E_{\text{radiated,TOA}} - E_{\text{solar,TOA}} - E_{\text{radiogenic}} - E_{\text{outgassed}} \equiv E_0$$
  where $E_{\text{radiated,TOA}} = \sum_i A_i (\rho_s c_{p,s} R_{\text{cell},i} + R_{\text{atm,TOA},i})$ and $E_{\text{solar,TOA}} = \sum_i A_i (\rho_s c_{p,s} S_{\text{cell},i} + S_{\text{atm,TOA},i})$ ensure seamless conservation across vacuum $\leftrightarrow$ atmospheric transitions.

See [planetary atmosphere credits](credits.md#planetary-atmosphere--boundary-layer-physics).
