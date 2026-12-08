#include "surface/persistence/DepartureLedgerScenarios.hpp"

namespace derivean::application::test::surface::persistence {

bool verifyCancelledReplayLedger(const render::device::GraphicsDevice& graphicsDevice) {
    return verifyPausedReplayRollback(graphicsDevice) &&
           verifyRunningReplayRollback(graphicsDevice) &&
           verifyDesktopSchedulerRollback(graphicsDevice);
}

} // namespace derivean::application::test::surface::persistence
