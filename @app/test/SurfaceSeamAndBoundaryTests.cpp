#include "GpuContractTests.hpp"
#include "surface/seams/SurfaceSeamChecks.hpp"
#include "surface/horizon/FreshHorizonTravelSamplingTests.hpp"
#include "surface/horizon/HorizonSeamChecks.hpp"
#include "surface/horizon/WarpedHorizonTravelSamplingTests.hpp"
#include "surface/persistence/PausedFlightReplayTests.hpp"
#include "surface/persistence/PostStepFlightReplayTests.hpp"
#include "surface/persistence/SurfaceReplayChecks.hpp"
#include "surface/transport/ShallowFlowChecks.hpp"

namespace derivean::application::test {

bool verifySurfaceSeamsMaterialIdentityAndBoundary88To90(const render::device::GraphicsDevice& graphicsDevice) {
    return verifyProbeHorizonSeamUpload(graphicsDevice) &&
           surface::seams::verifySeamRenderingZeroHoles88(graphicsDevice) &&
           surface::seams::verifySilicateMagmaIdentityPreserved89(graphicsDevice) &&
           surface::seams::verifyDomain3PhysicalBoundaryNoWrap90(graphicsDevice) &&
           surface::transport::verifyShallowDepthConservationAndRunoff131(graphicsDevice) &&
           surface::transport::verifyDonorSumPositivityLimiterCourant131(graphicsDevice) &&
           surface::transport::verifyElevatedBedElevationShiftInvariance131(graphicsDevice) &&
           surface::horizon::verifySurfaceHorizonRendering107(graphicsDevice) &&
           surface::horizon::verifyFreshHorizonTravelSampling(graphicsDevice) &&
           surface::persistence::verifyPausedFlightReplay(graphicsDevice) &&
           surface::persistence::verifyPostStepFlightReplay(graphicsDevice) &&
           surface::horizon::verifyWarpedHorizonTravelSampling(graphicsDevice) &&
           surface::persistence::verifyPathBDepartureLedgerUploadFailureRecovery107(graphicsDevice) &&
           surface::horizon::verifyDistantHorizonsSmoothLod108(graphicsDevice) &&
           surface::horizon::verifyCrustReliefPathIndependenceVolumeAndHighProbe108(graphicsDevice);
}

} // namespace derivean::application::test
