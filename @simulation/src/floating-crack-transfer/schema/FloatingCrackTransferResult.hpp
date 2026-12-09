#pragma once

#include "floating-crack-growth/schema/FloatingCrackGrowthResult.hpp"

#include <optional>

namespace derivean::simulation::floatingCrackTransfer {

struct FloatingCrackTransferResult {
    enum class Status { BothFacesRequireTension, BelowThreshold, AlreadyAtThreshold, GrowthUnresolved, Triggered };
    Status status = Status::BothFacesRequireTension;
    double secondIntensityWithFirstHeldPascalRootMeters = 0.0;
    std::optional<floatingCrackGrowth::FloatingCrackGrowthResult> firstGrowth;
    std::optional<floatingCrackGrowth::FloatingCrackGrowthResult> secondGrowth;
};

} // namespace derivean::simulation::floatingCrackTransfer
