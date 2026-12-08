#include "GpuContractTests.hpp"
#include "LiveSimulationSchedulerTests.hpp"
#include "clock/solar/SolarClockChecks.hpp"
#include "clock/warp/WarpClockChecks.hpp"
#include "clock/radiation/RadiationClockChecks.hpp"
#include "clock/replay/ReplayClockChecks.hpp"

namespace derivean::application::test {

bool verifyTimeEngineAndRadiativeContracts80To86(const render::device::GraphicsDevice& graphicsDevice) {
    return verifyLiveSimulationScheduler() &&
           verifyLiveSchedulerResetRetry(graphicsDevice) &&
           clock::solar::verifyContinuousSolarArcGpu80(graphicsDevice) &&
           clock::warp::verifyIceAlbedoAndOrbitalWarpDeterminism83(graphicsDevice) &&
           clock::radiation::verifyNoDeferredSurfaceRadiationShift84(graphicsDevice) &&
           clock::radiation::verifyPhysicalThermalColumnDepthAcrossDomains85(graphicsDevice) &&
           clock::radiation::verifyDoubleSingleSurfaceRadiationPrecision86(graphicsDevice) &&
           clock::replay::verifyGeologicalClockLiveResumeAndReplay132(graphicsDevice);
}

} // namespace derivean::application::test
