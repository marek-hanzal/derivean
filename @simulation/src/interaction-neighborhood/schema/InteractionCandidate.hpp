#pragma once
#include "interaction-neighborhood/schema/InteractionCandidateUse.hpp"
#include <cstdint>

namespace derivean::simulation {
struct InteractionCandidate {
    std::uint32_t point;
    InteractionCandidateUse use;
};
} // namespace derivean::simulation
