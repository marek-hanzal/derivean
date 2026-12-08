#include "surface/persistence/DepartureLedgerScenarios.hpp"

#include "clock/scheduling/DesktopSchedulerRollbackTests.hpp"

namespace derivean::application::test::surface::persistence {

bool verifyCancelledReplayLedger(const render::device::GraphicsDevice& graphicsDevice) {
    return verifyPausedReplayRollback(graphicsDevice) &&
           verifyRunningReplayRollback(graphicsDevice) &&
           clock::scheduling::verifyDesktopSchedulerRollback(graphicsDevice);
}

} // namespace derivean::application::test::surface::persistence
