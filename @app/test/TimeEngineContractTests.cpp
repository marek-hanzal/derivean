#include "GpuContractTests.hpp"
#include "LiveSimulationSchedulerTests.hpp"
#include "clock/solar/SolarClockChecks.hpp"
#include "clock/warp/WarpClockChecks.hpp"

namespace derivean::application::test {

bool verifyPlanetSchedulerAndSolarClock(const render::device::GraphicsDevice& graphicsDevice) {
    return verifyLiveSimulationScheduler() &&
           verifyLiveSchedulerResetRetry(graphicsDevice) &&
           clock::solar::verifyContinuousSolarArcGpu80(graphicsDevice) &&
           clock::warp::verifyIceAlbedoAndOrbitalWarpDeterminism83(graphicsDevice) &&
           clock::warp::verifyPlanetLiveClockAtGeologicalAges(graphicsDevice);
}

} // namespace derivean::application::test
