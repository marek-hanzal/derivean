# Two-layer planetary atmosphere contract

This document defines the authoritative GPU physical and memory contract for the two-layer dry planetary atmosphere on the SCVT sphere ([#380](https://github.com/marek-hanzal/derivean/issues/380), [#383](https://github.com/marek-hanzal/derivean/issues/383), [#384](https://github.com/marek-hanzal/derivean/issues/384)). It complements the [architecture overview](architecture.md) and [world authority contract](world-authority.md#volcanic-carriers-and-atmospheric-contract).

## Vertical structure and scope

Each SCVT Voronoi cell (~40,962 cells on the default Earth-like globe) carries a two-layer dry hydrostatic gaseous column (Vallis 2017, §3.3):

- **Lower layer (Layer 1 — planetary boundary layer / lower troposphere):** directly exchanges longwave radiation and bulk aerodynamic sensible heat with the surface (`bedrockElevation + fluidDepth`), experiences surface friction and topography in `#384`, and receives conservative surface outgassing (`#102`, `#18`).
- **Upper layer (Layer 2 — upper troposphere / stratosphere):** exchanges longwave radiation with the lower layer and deep space, exchanges convective enthalpy with the lower layer via dry adiabatic convective adjustment, and carries the upper circulation branch in `#384` and slow stratospheric aerosol in `#385`.

**Scope boundary:** `#380` / `#383` cover a dry, single-component ideal gas with two-stream grey radiative balance, bulk sensible heat, conservative dry convective adjustment, and a conservative outgassing source channel. Water vapor, latent phase condensation, clouds, and precipitation belong to `#102` / `#250`; 2-layer wind dynamics belong to `#384`; conservative tracer advection belongs to `#385`; atmospheric rendering, meteorological overlays, and wind audio belong to `#295`, `#254`, and `#266`.

## Authoritative GPU state layout and VRAM budget

Per-cell atmospheric state lives in a separate 16-byte-aligned `128 B` (`8 × float4`) storage buffer `GpuPlanetAtmosphereCellState` ([GpuPlanetAtmosphereCellState.hpp](../@engine/src/gpu/type/GpuPlanetAtmosphereCellState.hpp)), triple-buffered across 3 GPU slots via `activePlanetAtmosphereBufferIndex` and `protectedPreRecordPlanetAtmosphereBufferIndex` (preserving the `#299` pre-record rollback guarantee alongside `GpuPlanetCellState` (112 B) and `GpuPlanetMantleLayerState` (96 B) across multi-substep dynamics ping-pong). At 40,962 cells, three GPU slots occupy **15,729,408 B (15.00 MiB)** of VRAM without enlarging `GpuPlanetCellState`.

| Offset | `float4` group | Fields and SI units |
| ---: | --- | --- |
| 0 | `layerColumnMassDoubleSingle` | `lowerLayerMassKilogramsPerSquareMeter{High,Low}`, `upperLayerMassKilogramsPerSquareMeter{High,Low}` (`kg/m²`, 48-bit) |
| 16 | `lowerLayerMomentumAndTemperature` | `lowerLayerMomentumComponent{X,Y,Z}` (`kg/(m·s)`), `lowerLayerTemperatureKelvin` (`K`) |
| 32 | `upperLayerMomentumAndTemperature` | `upperLayerMomentumComponent{X,Y,Z}` (`kg/(m·s)`), `upperLayerTemperatureKelvin` (`K`) |
| 48 | `layerEnthalpyDoubleSingle` | `lowerLayerEnthalpyJoulesPerSquareMeter{High,Low}`, `upperLayerEnthalpyJoulesPerSquareMeter{High,Low}` (`J/m²`, 48-bit; $E_k = m_k c_p T_k$) |
| 64 | `cumulativeTopOfAtmosphereRadiativeLedger` | `cumulativeTopOfAtmosphereRadiatedJoulesPerSquareMeter{High,Low}`, `cumulativeTopOfAtmosphereAbsorbedSolarJoulesPerSquareMeter{High,Low}` (`J/m²`, 48-bit) |
| 80 | `outgassingSourceAndInstantaneousFluxes` | `pendingOutgassingMassKilogramsPerSquareMeter` (`kg/m²`), `pendingOutgassingEnthalpyJoulesPerSquareMeter` (`J/m²`), `topOfAtmosphereOutgoingLongwaveFluxWattsPerSquareMeter` (`W/m²`), `surfaceSensibleHeatFluxWattsPerSquareMeter` (`W/m²`) |
| 96 | `cumulativeOutgassedLedger` | `cumulativeOutgassedMassKilogramsPerSquareMeter{High,Low}` (`kg/m²`, 48-bit), `cumulativeOutgassedEnthalpyJoulesPerSquareMeter{High,Low}` (`J/m²`, 48-bit) |
| 112 | `cumulativeSurfaceAndOutgassedGeopotentialLedger` | `cumulativeSurfaceGeopotentialWorkJoulesPerSquareMeter{High,Low}`, `cumulativeOutgassedSurfaceGeopotentialJoulesPerSquareMeter{High,Low}` (`J/m²`, 48-bit) |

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

- **Outgassing consumption & moving-surface geopotential work:** Positive `pendingOutgassingMassKilogramsPerSquareMeter` and `pendingOutgassingEnthalpyJoulesPerSquareMeter` are added conservatively to the lower layer (`m_1`, `E_1`), booked identically into the 48-bit cumulative outgassed mass, enthalpy, and surface-geopotential (`pendingMass * Phi_surface`) ledgers, and cleared to zero on the same step before radiative-convective evolution. Whenever kinematic isostasy or fluid depth changes surface elevation $z_s = b + h$ under an existing air column, the exact moving-boundary lifting work $(m_1 + m_2) g \Delta z_s$ is booked in 48-bit double-single into `cumulativeSurfaceGeopotentialWork` (identically `0.0` on fixed topography or vacuum).
- **Coupled live & geological macro-step:** Both `PlanetContinuumCellUpdate` and `PlanetRadiativeJump` advance the coupled 3-reservoir system $(E_s, E_1, E_2)$ using an unconditionally stable implicit $3 \times 3$ Backward Euler Newton step (with adaptive substeps on large geological jumps in `PlanetRadiativeJump` to resolve radiative-convective equilibrium and phase transitions without stepping wind dynamics across millennia), and exact closed-form exponential transfer when radiation is disabled.
- **Global energy and mass closure (Suarez & Takacs 1995 §3.2 eq. 23; Berrisford et al. 2011 §4.4 eq. 9):**
  $$M_{\text{atmosphere}} - M_{\text{outgassed}} \equiv M_{\text{atmosphere},0}$$
  $$E_{\text{surface}} + E_{\text{mantle}} + E_{\text{atmosphere,lower}} + E_{\text{atmosphere,upper}} + K_{\text{atmosphere}} + E_{\Phi,\text{surface}} + E_{\text{radiated,TOA}} - E_{\text{solar,TOA}} - E_{\text{radiogenic}} - E_{\text{outgassed}} - E_{\Phi,\text{outgassed}} - W_{\Phi,\text{surface}} \equiv E_0$$
  where $K_{\text{atmosphere}} = \sum_i A_i \big(|\mathbf{P}_{1,i}|^2 / (2 m_{1,i}) + |\mathbf{P}_{2,i}|^2 / (2 m_{2,i})\big)$, $E_{\Phi,\text{surface}} = \sum_i A_i (m_{1,i} + m_{2,i}) g (b_i + h_i)$, $E_{\text{radiated,TOA}} = \sum_i A_i (\rho_s c_{p,s} R_{\text{cell},i} + R_{\text{atm,TOA},i})$, and $E_{\text{solar,TOA}} = \sum_i A_i (\rho_s c_{p,s} S_{\text{cell},i} + S_{\text{atm,TOA},i})$ ensure seamless conservation across vacuum $\leftrightarrow$ atmospheric transitions, topographic flow, and active wind spin-up.

## Two-layer SCVT wind dynamics (#384)

When `PlanetPhysicsToggles::enablePlanetaryAtmosphere` and `PlanetAtmosphereConfiguration::enableAtmosphericDynamics` are both `true`, live planetary steps (`PlanetStep`) execute two dedicated dynamics passes after surface/radiative equilibration (`PlanetAtmosphereEdgeFlux` and `PlanetAtmosphereCellUpdate`), subdivided into deterministic CFL-safe substeps (`computeAtmosphereDynamicsSubstepSchedule`, $\Delta t_{\max} = \text{CFL}_{\max} \Delta x_{\min} / (\sqrt{\gamma R_d T_{\text{ref}}} + U_{\text{bound}})$). The required wind-speed ceiling $U_{\text{bound}}$ (`ComputeAtmosphereDynamicsWaveSpeedBound.cpp`) bounds observed winds (with $1.25\times$ headroom), GPU-measured peak wave speeds across all substeps (`PlanetAtmosphereCellUpdate` `u1` workgroup `InterlockedMax` telemetry), thermal-contrast scaling, and the exact 1D compressible Riemann rarefaction escape speed (LeVeque 2002; Cantwell 2022) for gas–vacuum expansion. When a step requires more substeps than `maximumDynamicsSubstepsPerDispatch`, `computeAtmosphereDynamicsSubstepSchedule` never stretches $\Delta t_{\text{substep}} > \Delta t_{\max}$; instead it caps the chunk at `maximumDynamicsSubstepsPerDispatch × dt_max` with explicit `remainingDurationSeconds`, and `DispatchPlanetContinuum` executes bounded CFL-safe chunks (or cleanly rejects the step before mutating GPU state if the chunk ceiling is exceeded). Geological jumps (`PlanetRadiativeJump`) remain purely radiative-convective without minute-scale wind stepping.

### Transient edge-flux buffer and dynamics bindings

- **`GpuPlanetAtmosphereEdgeFlux` (`64 B`, `4 × float4`, `alignas(16)`):** single-buffered transient storage (`122,880 × 64 B = 7.50 MiB` on the default 40,962-cell SCVT globe; [GpuPlanetAtmosphereEdgeFlux.hpp](../@engine/src/gpu/type/GpuPlanetAtmosphereEdgeFlux.hpp)):
  - `#0` (`+0`): `(lowerMassFlux [kg/s], lowerTotalEnergyFlux [W], lowerNetNormalMomentumFirst [N], lowerNetNormalMomentumSecond [N])`
  - `#1` (`+16`): `(lowerTangentialMomentumFlux.{x,y,z} [N], reserved)`
  - `#2` (`+32`): `(upperMassFlux [kg/s], upperTotalEnergyFlux [W], upperNetNormalMomentumFirst [N], upperNetNormalMomentumSecond [N])`
  - `#3` (`+48`): `(upperTangentialMomentumFlux.{x,y,z} [N], reserved)`
- **`PlanetAtmosphereDynamicsUniforms` (`64 B`, `4 × float4`, `b0, space2`)** paired with `PlanetAtmosphereUniforms` (`b1, space2`):
  - `#0`: `(edgeCount [uint], cellCount [uint], substepDeltaSeconds, signedCoriolisAngularVelocityRadiansPerSecond)`
  - `#1`: `(surfaceMomentumDragCoefficient, orographicDragCoefficient, orographicDragScaleHeightMeters, referenceSurfaceElevationMeters)`
  - `#2`: `(targetLowerLayerMassFraction, verticalMassExchangeTimescaleSeconds, verticalMomentumMixingTimescaleSeconds, upperLayerRayleighDampingTimescaleSeconds)`
  - `#3`: `(maximumEdgeOutflowDonorFraction, minimumRegularizationColumnMass, adiabaticIndexGamma, dynamicsEnabledFlag)`
- **Pipelines:** `PlanetAtmosphereEdgeFlux.comp.slang` binds `4` readonly (`t0` edges, `t1` topologies, `t2` cells, `t3` atmosphereIn), `1` readwrite (`u0` atmosphereEdgeFluxes), `2` uniform (`b0`, `b1`); `PlanetAtmosphereCellUpdate.comp.slang` binds `5` readonly (`t0` topologies, `t1` edges, `t2` cells, `t3` atmosphereIn, `t4` atmosphereEdgeFluxes), `2` readwrite (`u0` atmosphereOut, `u1` peakWaveSpeedBits), `2` uniform (`b0`, `b1`).

### Well-balanced hydrostatic reconstruction over orography (Audusse et al. 2004; Vallis 2017)

On each SCVT edge $e = (L, R)$ over physical surface elevation $z_s = b + h$ (`bedrockElevation + fluidDepth`, pairwise difference $\Delta \Phi_s = g((b_R - b_L) + (h_R - h_L))$ evaluated in double-single) and interface geopotential $\Phi_{12} = \Phi_s + R_d T_1 \ln(1 + m_1 / m_2)$:

- Reconstruct total and upper interface masses in 48-bit double-single (`AtmosphereDoubleSingleMath.slang`; Priest 1991; Hida, Li & Bailey 2001; Joldeş, Muller & Popescu 2017; Cody & Waite 1980) at $\max(\Phi_{s,L}, \Phi_{s,R})$ and $\max(\Phi_{12,L}, \Phi_{12,R})$: $w_{1,c} = \exp(-\max(0, \pm \Delta \Phi_s)/(R_d T_{1,e}))$, $m_{\text{tot},c}^* = m_{\text{tot},c} w_{1,c}$, $w_{2,c} = \exp(-\max(0, \pm \Delta \Phi_{12})/(R_d T_{2,e}))$, $m_{2,c}^* = m_{2,c} w_{2,c}$, and reconstruct the lower-layer interface mass with the Audusse et al. (2004) hydrostatic upper bound as $m_{1,c}^* = \min(m_{1,c} w_{1,c},\ \max(0, m_{\text{tot},c}^* - m_{2,c}^*))$ when $m_{1,c} > 0$ (and $0$ when $m_{1,c} = 0$). This vanishes identically for BOTH constant-$m_1/m_2$ ($w_2 = w_1$) AND horizontal-interface ($m_2 = \text{const}$, $\Phi_{12} = \text{const}$, $w_2 = 1 \ge w_1$) isothermal rest states over arbitrary relief while preventing upper-layer mass leakage and preserving positive Rusanov damping on baroclinic internal shear modes ($w_2 < w_1$).
- Evaluate Local Lax-Friedrichs / Rusanov fluxes (Rusanov 1961; Harten, Lax & van Leer 1983) with acoustic wave speed $c_k = \sqrt{\gamma R_d T_k}$, specific total energy $h_{\text{tot},k} = c_p T_k + \Phi_s + \frac{1}{2}|\mathbf{u}_k|^2$ (Suarez & Takacs 1995 §3.2 eq. 23), and per-edge positivity outflow cap $|F_{m,k}| \le \alpha_{\text{cap}} A_{\text{donor}} m_{k,\text{donor}} / \Delta t$ ($\alpha_{\text{cap}} = 0.15$).
- Evaluate exact well-balanced edge pressure jumps:
  $$\Delta \Pi_{1,e} = \bar{m}_{1,e}^* \left[ R_d T_{1,e} \frac{m_{\text{tot},R}^* - m_{\text{tot},L}^*}{\max(\bar{m}_{\text{tot},e}^*, m_{\text{floor}})} + R_d \bar{f}_e (T_{1,R} - T_{1,L}) \right], \qquad f(r) = 1 - \frac{\ln(1 + r)}{r}$$
  $$\Delta \Pi_{2,e} = R_d T_{2,e} (m_{2,R}^* - m_{2,L}^*) + R_d \bar{m}_{2,e}^* (T_{2,R} - T_{2,L})$$
  with net normal momentum fluxes $F_{\text{net},k,L} = L_e (F_{P,k}^{\text{adv}} + \frac{1}{2}\Delta \Pi_{k,e})$ and $F_{\text{net},k,R} = L_e (F_{P,k}^{\text{adv}} - \frac{1}{2}\Delta \Pi_{k,e})$. For any isothermal hydrostatic atmosphere at rest (both constant-$m_1/m_2$ and constant-$\Phi_{12}$ horizontal interface), every mass, momentum, and total-energy flux vanishes to double-single precision (`|v| < 1e-5 m/s` over `0..8,000 m` relief).

### Coriolis, drag dissipation, vertical overturning, and atomic rollback

- **Coriolis & tangent projection:** After conservative flux divergence and projection onto `unitNormal`, both layers undergo exact kinetic-energy-conserving rotation by $\theta = 2 \Omega n_y \Delta t$ (`CoriolisRotation.slang`), preserving signed $\Omega$ (`abs(Omega) > 0`) for $+\Omega$, $0$, and $-\Omega$ symmetry controls (Held & Suarez 1994).
- **Surface/orographic drag (Garratt 1992):** Implicit lower-layer damping $\mathbf{P}_1 \leftarrow \mathbf{P}_1 / (1 + \Delta t (\gamma_{\text{surf}} + \gamma_{\text{oro}}))$ with $\gamma_{\text{surf}} = \rho_{\text{air},s} C_D U_{\text{eff}} / m_1$ and $\gamma_{\text{oro}} = (\rho_{\text{air},s} C_{D,\text{oro}} U_{\text{eff}} / m_1) \max(0, z_s - z_{\text{ref}}) / H_{\text{oro}}$; upper layer stays quasi-frictionless for jet streams.
- **Conservative vertical overturning & 48-bit hydrostatic total-energy closure:** Sigma-layer mass excess $\Delta m_{1 \to 2} = (1 - e^{-\Delta t/\tau_{\text{vert}}})((1 - f_1)m_1 - f_1 m_2)$ (clamped to $[-0.5 m_2, 0.5 m_1]$) advects upwind momentum and specific total energy $c_p T + \frac{1}{2}|\mathbf{u}|^2$ between layers at common cell $\Phi_s$, paired with optional conservative vertical shear mixing. Updating local total energy in 48-bit double-single via $\Delta(E_k + K_k) = \Delta E_{\text{tot},k} - \Delta m_k \Phi_s$ and recovering $E_k^{\text{new}} = (E_k + K_k)^{\text{new}} - K_k^{\text{new}}$ converts both topographic potential-energy exchange and drag/shear/projection kinetic losses conservatively into internal thermal enthalpy.
- **Multi-substep & mid-step rejection rollback (`#299`, `#384`):** Triple-buffered planet/mantle and atmosphere slots protect `protectedPreRecordPlanetBufferIndex` and `protectedPreRecordPlanetAtmosphereBufferIndex` across all substeps and microsteps on a command buffer. Both null-fence submission failure (`rollbackPendingFrameSubmission`) and mid-step dispatch rejection after Pass B mutates a working slot (`rollbackRejectedFrameSimulationRecording`) restore untouched pre-frame GPU slots, simulation clocks, step counts, `microStepAccumulatorSeconds`, and `pendingSingleStepCount`, and suppress state publication in `resolveGpuFrameSubmissionFence` even when desktop presentation submits the command buffer with a valid fence.

See [planetary atmosphere credits](credits.md#planetary-atmosphere--boundary-layer-physics).
