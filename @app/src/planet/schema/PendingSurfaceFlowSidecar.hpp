#pragma once

#include "planet-storage/schema/Operation.hpp"

#include <cstdint>
#include <filesystem>

namespace derivean::application {

// Tracks a sidecar .sflow binary persistence file paired with an asynchronous .drvplanet load.
struct PendingSurfaceFlowSidecar {
    bool active = false;
    std::uint64_t operationNumber = 0U;
    engine::planetStorage::OperationKind kind = engine::planetStorage::OperationKind::load;
    std::filesystem::path sidecarPath{};
};

} // namespace derivean::application
