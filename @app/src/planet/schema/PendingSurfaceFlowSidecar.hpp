#pragma once

#include "planet-storage/schema/Operation.hpp"

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <vector>

namespace derivean::application {

// Tracks a sidecar .sflow binary persistence payload (DRVSFLOW) paired with an asynchronous .drvplanet save/load.
struct PendingSurfaceFlowSidecar {
    bool active = false;
    std::uint64_t operationNumber = 0U;
    engine::planetStorage::OperationKind kind = engine::planetStorage::OperationKind::save;
    std::filesystem::path sidecarPath{};
    std::vector<std::byte> encodedBytes{};
};

} // namespace derivean::application
