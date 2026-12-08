#include "surface/persistence/SurfaceReplayChecks.hpp"
#include "surface/persistence/DepartureLedgerScenarios.hpp"

namespace derivean::application::test::surface::persistence {

bool verifyPathBDepartureLedgerUploadFailureRecovery107(const render::device::GraphicsDevice& graphicsDevice) {
    return verifyActiveReplayLedgerRetry(graphicsDevice) &&
           verifyIdleReplayLedgerRetry(graphicsDevice) &&
           verifyCancelledReplayLedger(graphicsDevice);
}

} // namespace derivean::application::test::surface::persistence
