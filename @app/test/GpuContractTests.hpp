#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"

namespace derivean::application::test {

bool verifyProbeHorizonSeamUpload(const render::device::GraphicsDevice& graphicsDevice);
bool verifyResidentHorizonSeam(const render::device::GraphicsDevice& graphicsDevice);
bool verifyProbeReadbackMapRecovery(const render::device::GraphicsDevice& graphicsDevice);
bool verifySurfaceMaterialFresnel(const render::device::GraphicsDevice& graphicsDevice);

// Verifies issue #73: race-free two-way GPU AMR coupling produces bit-identical results across
// repeated runs on nonuniform data and samples the committed pre-restriction coarse state.
bool verifyDeterministicSurfaceCouplingOverlap(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& gpuSimulationEngine
);

// Verifies issue #72: same-site re-landing preserves live evolved GPU state bit-identically,
// distant antipode detour + time advance + return matches a no-detour reference world, and
// opening/closing regions preserves global planetary mass and thermal budgets.
bool verifyLandingPersistenceAndWorldAccounting(
    const render::device::GraphicsDevice& graphicsDevice
);

bool verifySameAnchorLanding(const render::device::GraphicsDevice& graphicsDevice);
bool verifyLandingCancelsOrbitalWarp(const render::device::GraphicsDevice& graphicsDevice);
bool verifyLandingReplayAcrossOrbitalWarp(const render::device::GraphicsDevice& graphicsDevice);
bool verifySurfaceControlWaitsForLanding(const render::device::GraphicsDevice& graphicsDevice);
bool verifyLandingPlanetCurrent(const render::device::GraphicsDevice& graphicsDevice);

// Verifies Slice 1 & #76: live GPU Stefan-Boltzmann radiative cooling and multi-month/multi-year deep-time
// jumps conserve E_thermal + E_radiated == E_0 across the global SCVT planet and all 4 surface domains,
// match the FP64 reference across live frame durations without ULP residual bias, and preserve detour replay.
bool verifyRadiativeCoolingAndDeepTimeJump(
    const render::device::GraphicsDevice& graphicsDevice
);

bool verifyIndependentSolarHeating(const render::device::GraphicsDevice& graphicsDevice);
bool verifyLivePhaseOptics(const render::device::GraphicsDevice& graphicsDevice);
bool verifySurfaceLedgerPrecision(const render::device::GraphicsDevice& graphicsDevice);
bool verifySurfaceEditAndCompositeLedgerPrecision(const render::device::GraphicsDevice& graphicsDevice);
bool verifyNearSurfaceMotion(const render::device::GraphicsDevice& graphicsDevice);
bool verifySubmergedLight(const render::device::GraphicsDevice& graphicsDevice);

bool verifyHudSnapshotClock(const render::device::GraphicsDevice& graphicsDevice);
bool verifyHudFrameTiming(const render::device::GraphicsDevice& graphicsDevice);
bool verifyMaterialInspectorClearsStaleValues(const render::device::GraphicsDevice& graphicsDevice);
bool verifyLocalGameClock(const render::device::GraphicsDevice& graphicsDevice);
bool verifyHudUploadRecovery(const render::device::GraphicsDevice& graphicsDevice);
bool verifyInPlaceSurfaceRollback(const render::device::GraphicsDevice& graphicsDevice);

// Verifies #75: an in-flight planet diagnostics readback survives subsequent probe-only frames without
// being dropped and stamps the CPU planet state with the exact captured step count and timestamp.
bool verifyAsyncPlanetReadbackSurvival(
    const render::device::GraphicsDevice& graphicsDevice
);

bool verifyLiveTemperatureRate(const render::device::GraphicsDevice& graphicsDevice);

bool verifyCrustAgePrecision(const render::device::GraphicsDevice& graphicsDevice);
bool verifyPlanetReadbackStepDuration171(const render::device::GraphicsDevice& graphicsDevice);
bool verifyBlockingPlanetInspectionPreservesAsyncSnapshot(const render::device::GraphicsDevice& graphicsDevice);
bool verifyDeferredPlanetReadbackAcrossFrameSteps(const render::device::GraphicsDevice& graphicsDevice);
bool verifySharedReplayFenceRetirement(const render::device::GraphicsDevice& graphicsDevice);
bool verifyProbeReadbackAcrossFramePasses(const render::device::GraphicsDevice& graphicsDevice);

bool verifyWaterViscosity146(const render::device::GraphicsDevice& graphicsDevice);
bool verifySurfaceEnthalpyTransport(const render::device::GraphicsDevice& graphicsDevice);
bool verifySurfaceProbeViscosity(const render::device::GraphicsDevice& graphicsDevice);
bool verifyLandingThinFilm(const render::device::GraphicsDevice& graphicsDevice);

// Verifies Slice 2 & #77: conserved total enthalpy latent-heat solidification transitions molten Peridotite
// through crystal mush into rheologically locked solid Peridotite below 1400 K across planet & all 4 surface
// domains, arrests flow to 0 m/s, preserves lithology & energy conservation, and keeps global/surface phase identical.
bool verifyPhaseTransitionAndSolidification77(
    const render::device::GraphicsDevice& graphicsDevice
);

// Verifies #77 mixed melt/crust AMR coupling conservation: sealed frozen rings, partially-open rings
// with unequal donor capacities, and single shallow donors conserve composite volume & enthalpy relative
// to the local exchange size without moving locked exterior crust cells.
bool verifyMixedPhaseBoundaryCouplingConservation77(
    const render::device::GraphicsDevice& graphicsDevice
);

bool verifyRefluxMomentum303(const render::device::GraphicsDevice& graphicsDevice);

// Verifies #78: fresh landings, replay origins, and exposed shift fallback cells hand off authoritative
// conserved column enthalpy across Peridotite liquidus boundaries and isothermal Water freezing plateaus.
bool verifyEnthalpyHandoffAcrossPhaseBoundaries78(
    const render::device::GraphicsDevice& graphicsDevice
);

// Verifies #74: returning to a cached region after short (320-step) and long (1280-step) detours stays O(1)
// non-blocking on the caller thread, advances catch-up within an explicit per-frame budget, and matches bit-identically.
bool verifyBudgetedReplayFrameTime74(
    const render::device::GraphicsDevice& graphicsDevice
);

// Verifies #137: bounded run-length replay event ledger, complete resident replay memory accounting,
// 24h 60 Hz & variable-delta bounds, prefix-pruning clock invariance, cancellation rollback, and
// bit-exact Path A / Path B / #113 GPU replay.
bool verifyBoundedReplayLedger137(
    const render::device::GraphicsDevice& graphicsDevice
);

bool verifyReplayJournalFrameRollback(const render::device::GraphicsDevice& graphicsDevice);

// Verifies Slice 3 (#79 & #82): GPU Faint Young Sun insolation, continuous tidal spin-down, axial obliquity
// polar caps on a sunlit Water world, right-ascension terminator alignment, 48-bit conservation, and Coriolis.
bool verifySolarAstronomyAndCoriolis79(
    const render::device::GraphicsDevice& graphicsDevice
);

// Verifies #88 (zero holes at surface resolution seams after walking reanchors), #89 (SilicateMagma
// thermodynamic identity preserved through lockup), and #90 (physical Domain 3 boundary without 32 km wrap).
bool verifySurfaceSeamsMaterialIdentityAndBoundary88To90(
    const render::device::GraphicsDevice& graphicsDevice
);

// Verifies #80/#83/#84/#85/#86 & Orbital Time-Warp: phase-coupled ice-albedo feedback invariance,
// multi-frame orbital time-warp determinism, zero deferred 2 s radiation shift, physical thermal column depth,
// and 48-bit double-single live surface radiation accuracy on cold solid and hot molten Peridotite.
bool verifyTimeEngineAndRadiativeContracts80To86(
    const render::device::GraphicsDevice& graphicsDevice
);

bool verifyHorizonFlow159(const render::device::GraphicsDevice& graphicsDevice);
bool verifyHorizonInspectionRates348(const render::device::GraphicsDevice& graphicsDevice);

// Verifies #81 (replay-owned historical anchor during mid-replay redirects) and #87 (epoch-synchronized
// walking reanchor fallback even while an earlier pre-jump async HUD readback is in flight).
bool verifyReplayAnchorAndPostJumpSync81And87(
    const render::device::GraphicsDevice& graphicsDevice
);

bool verifyStaleOrbitalSurfaceEpoch220(const render::device::GraphicsDevice& graphicsDevice);

bool verifyIndependentRadiogenicHeating(const render::device::GraphicsDevice& graphicsDevice);

// Verifies Slice 4.1 (#93): GPU 4-isotope radiogenic heating, mantle thermal reservoir, conductive/convective
// crust growth, CPU/GPU parity, 48-bit 5-term energy closure, and insulated radiogenic deep-time jumps.
bool verifyInteriorThermalEngineAndCrustGrowth93(
    const render::device::GraphicsDevice& graphicsDevice
);

bool verifyShorelineLocomotion203(const render::device::GraphicsDevice& graphicsDevice);
bool verifySwimmingSupport323(const render::device::GraphicsDevice& graphicsDevice);
bool verifyHudPreservesReanchoredCollisionProbe(const render::device::GraphicsDevice& graphicsDevice);

// Verifies #110: 1:1 original Walk/Jump/Gravity/Step-up/Cliff-Collision, Fly controls, Z zoom,
// Shift+Click crosshair teleport, and Metal GPU 5-point capsule footprint probe.
bool verifyPlayerLocomotionAndCollision110(
    const render::device::GraphicsDevice& graphicsDevice
);
bool verifyFlyFootSupportRate228(const render::device::GraphicsDevice& graphicsDevice);

bool verifyPlayerSupportBySurfaceMaterial(const render::device::GraphicsDevice& graphicsDevice);
bool verifySurfaceProbeColumnMeasurements(const render::device::GraphicsDevice& graphicsDevice);

// Verifies Kasten-Young directional solar + 3-lobe hemisphere + ground-bounce lighting,
// 4-cascade CSM cast shadows, warm-sun vs cool-blue shadow separation, and AgX tone mapping.
bool verifySurfaceLightingAndCastShadows(
    const render::device::GraphicsDevice& graphicsDevice
);

bool verifySurfaceMaterialGrain(const render::device::GraphicsDevice& graphicsDevice);

bool verifySurfaceQuadCapacity(const render::device::GraphicsDevice& graphicsDevice);

// Verifies #126: physical 1 AU Sun disc with Eddington limb darkening, terrain/globe Reversed-Z occlusion,
// optical-depth-gated Rayleigh/Mie sky dome (vacuum 0 Pa vs 1-bar blue sky), and sidereal starfield rotation.
bool verifySubmergedSkyRefraction(const render::device::GraphicsDevice& graphicsDevice);

bool verifySkyDomeAndPhysicalSun126(
    const render::device::GraphicsDevice& graphicsDevice
);

bool verifySiderealStarSampling(const render::device::GraphicsDevice& graphicsDevice);

// Verifies Slice 4.4 (#97): bit-identical geological orbital time-warp across warp speeds and frame budgets,
// authoritative GPU diagnostic map overlays (3D globe & 2:1 flat map), area-weighted elevation histogram,
// and same-seed GPU A/B ablation comparison.
bool verifyGeologicalWarpOverlaysAndAblation97(
    const render::device::GraphicsDevice& graphicsDevice
);

bool verifyOrbitalWarpWorkBudget(const render::device::GraphicsDevice& graphicsDevice);

// Verifies #113: route-independent & anchor-orientation-independent base terrain (including near the North Pole)
// and physical-location persistence of local surface modifications across flight beyond D3, orbital cache hit,
// LRU cache eviction, elapsed simulation time, and repeated revisits without duplication.
bool verifyRouteIndependenceAndLocalPersistence113(
    const render::device::GraphicsDevice& graphicsDevice
);
bool verifyPersistentSiteShoreline(const render::device::GraphicsDevice& graphicsDevice);
bool verifyDepartureLedgerSurvivesCancelledShift(const render::device::GraphicsDevice& graphicsDevice);

// Sub-5-second core GPU physics & mathematics loop (conservation, AMR coupling, radiative/solar/phase,
// +100y emergent interior/isostasy, #95 cap/remelt felsic balance, sky fallback & #110 player collision).
bool verifyFastPhysicsAndMathContracts(
    const render::device::GraphicsDevice& graphicsDevice
);

} // namespace derivean::application::test
