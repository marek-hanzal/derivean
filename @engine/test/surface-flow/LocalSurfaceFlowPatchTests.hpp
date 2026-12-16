#pragma once

#include <memory>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::planetRun {
struct Snapshot;
} // namespace derivean::engine::planetRun

namespace derivean::engine::test {

bool checkAuthoritativeEquationOfStateAlbedoParity(const planetRun::Snapshot& world, core::WorkQueue& workQueue);
bool checkCoupledFluidDomainsAndPersistence();
bool checkSurfaceFlowCoherenceAndInterGroupTransmission(
    std::shared_ptr<const planetRun::Snapshot> sharedWorld = nullptr);
bool checkLocalSurfaceFlowPatch();

} // namespace derivean::engine::test
