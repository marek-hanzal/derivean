#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"

namespace derivean::application::test {

bool verifyRadiativeCoolingAndDeepTimeJump(const render::device::GraphicsDevice& graphicsDevice);
bool verifyIndependentSolarHeating(const render::device::GraphicsDevice& graphicsDevice);
bool verifyLivePhaseOptics(const render::device::GraphicsDevice& graphicsDevice);
bool verifyRegionalSurfaceRelief();
bool verifySurfaceCoolingSession();
bool verifyPlanetEventMap(const render::device::GraphicsDevice& graphicsDevice);
bool verifySurfaceHudLayout(const render::device::GraphicsDevice& graphicsDevice);
bool verifyPlanetSurface(render::device::GraphicsDevice& graphicsDevice);
bool verifyThermalGlobeSky(const render::device::GraphicsDevice& graphicsDevice);
bool verifyEclipseOptics(const render::device::GraphicsDevice& graphicsDevice);
bool verifyHudSnapshotClock(const render::device::GraphicsDevice& graphicsDevice);
bool verifyHudFrameTiming(const render::device::GraphicsDevice& graphicsDevice);
bool verifyMaterialInspectorClearsStaleValues(const render::device::GraphicsDevice& graphicsDevice);
bool verifyHudUploadRecovery(const render::device::GraphicsDevice& graphicsDevice);
bool verifyAsyncPlanetReadbackSurvival(const render::device::GraphicsDevice& graphicsDevice);
bool verifyLiveTemperatureRate(const render::device::GraphicsDevice& graphicsDevice);
bool verifyCrustAgePrecision(const render::device::GraphicsDevice& graphicsDevice);
bool verifyPlanetReadbackStepDuration171(const render::device::GraphicsDevice& graphicsDevice);
bool verifyBlockingPlanetInspectionPreservesAsyncSnapshot(const render::device::GraphicsDevice& graphicsDevice);
bool verifyDeferredPlanetReadbackAcrossFrameSteps(const render::device::GraphicsDevice& graphicsDevice);
bool verifyWaterViscosity146(const render::device::GraphicsDevice& graphicsDevice);
bool verifyPhaseTransitionAndSolidification77(const render::device::GraphicsDevice& graphicsDevice);
bool verifySolarAstronomyAndCoriolis79(const render::device::GraphicsDevice& graphicsDevice);
bool verifyPlanetSchedulerAndSolarClock(const render::device::GraphicsDevice& graphicsDevice);
bool verifyIndependentRadiogenicHeating(const render::device::GraphicsDevice& graphicsDevice);
bool verifyInteriorThermalEngineAndCrustGrowth93(const render::device::GraphicsDevice& graphicsDevice);
bool verifySiderealStarSampling(const render::device::GraphicsDevice& graphicsDevice);
bool verifyGeologicalWarpOverlaysAndAblation97(const render::device::GraphicsDevice& graphicsDevice);
bool verifyOrbitalWarpWorkBudget(const render::device::GraphicsDevice& graphicsDevice);
bool verifyFastPhysicsAndMathContracts(const render::device::GraphicsDevice& graphicsDevice);
bool verifyPlanetAuthorityAndResetRetry(const render::device::GraphicsDevice& graphicsDevice);

} // namespace derivean::application::test
