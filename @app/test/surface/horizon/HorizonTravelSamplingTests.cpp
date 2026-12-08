#include "surface/horizon/HorizonSeamChecks.hpp"

#include "surface/horizon/FreshHorizonTravelSamplingTests.hpp"
#include "surface/persistence/PausedFlightReplayTests.hpp"
#include "surface/persistence/PostStepFlightReplayTests.hpp"
#include "surface/horizon/WarpedHorizonTravelSamplingTests.hpp"

namespace derivean::application::test::surface::horizon {

bool verifySpatialPlanetSamplingOnTravel107(const render::device::GraphicsDevice& graphicsDevice) {
    return verifyFreshHorizonTravelSampling(graphicsDevice) &&
           persistence::verifyPausedFlightReplay(graphicsDevice) &&
           persistence::verifyPostStepFlightReplay(graphicsDevice) &&
           verifyWarpedHorizonTravelSampling(graphicsDevice);
}

} // namespace derivean::application::test::surface::horizon
