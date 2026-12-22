#pragma once

#include <cstdint>

namespace derivean::simulation::columnImpacts::detail {

struct ScoredMacroCraterEntry {
    double retentionScore = 0.0;
    std::uint32_t recordIndex = 0U;
};

} // namespace derivean::simulation::columnImpacts::detail
