#pragma once

#include "impacts/type/Impacts.hpp"

#include <memory>
#include <vector>

namespace derivean::impacts {

// Preserved geological impact craters & multi-ring basins accumulated across deep time
// (Holsapple 1993; Neukum & Ivanov 1994).
struct ImpactState {
    std::shared_ptr<const std::vector<PrimordialImpactor>> impactors;
    std::vector<ImpactCrater> craters;
    bool operator==(const ImpactState&) const = default;
};

} // namespace derivean::impacts
