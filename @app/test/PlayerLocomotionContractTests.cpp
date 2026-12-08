#include "FineCollisionPatchTests.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "GpuContractTests.hpp"
#include "player/probe/ConservativeCrosshairChecks.hpp"
#include "player/motion/MotionChecks.hpp"
#include "player/support/SupportChecks.hpp"
#include "player/buoyancy/BuoyancyChecks.hpp"

namespace derivean::application::test {

bool verifyPlayerLocomotionAndCollision110(const render::device::GraphicsDevice& graphicsDevice) {
    return verifySwimmingSupport323(graphicsDevice) &&
           verifySurfaceProbeColumnMeasurements(graphicsDevice) &&
           verifyPlayerSupportBySurfaceMaterial(graphicsDevice) &&
           player_contract::probe::verifyConservativeCrosshairProbe172(graphicsDevice) &&
           verifyHudPreservesReanchoredCollisionProbe(graphicsDevice) &&
           player_contract::motion::verifyPlayerBasicMotion() &&
           player_contract::support::verifyPlayerFootprintSupport(graphicsDevice) &&
           player_contract::buoyancy::verifyPlayerWaveBuoyancy(graphicsDevice) &&
           verifyShorelineLocomotion203(graphicsDevice) &&
           verifyFineCollisionPatchAlignment(graphicsDevice);
}

} // namespace derivean::application::test
