#pragma once
#include "world-flux/schema/FaceProposal.hpp"
#include "world-transfer/schema/MaterialMove.hpp"
#include "world-volume/schema/VolumePartition.hpp"
#include <vector>

namespace derivean::world {
struct TransferInterval {
    double epochSeconds{};
    double localSeconds{};
    std::vector<MaterialMove> moves{};
    std::vector<FaceProposal> faces{};
    std::optional<VolumePartition> partition{};
};
} // namespace derivean::world
