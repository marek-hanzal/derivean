#pragma once

namespace derivean::render::device { class GraphicsDevice; }

namespace derivean::application::test::surface::persistence {

bool verifyActiveReplayLedgerRetry(const render::device::GraphicsDevice& graphicsDevice);
bool verifyIdleReplayLedgerRetry(const render::device::GraphicsDevice& graphicsDevice);
bool verifyCancelledReplayLedger(const render::device::GraphicsDevice& graphicsDevice);

bool verifyPausedReplayRollback(const render::device::GraphicsDevice& graphicsDevice);
bool verifyRunningReplayRollback(const render::device::GraphicsDevice& graphicsDevice);
bool verifyDesktopSchedulerRollback(const render::device::GraphicsDevice& graphicsDevice);

} // namespace derivean::application::test::surface::persistence
