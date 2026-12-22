#pragma once

#include "crustal-impacts/schema/RegionalGenerationMaterialEnvelope.hpp"

#include <array>
#include <cstdint>

namespace derivean::simulation::crustalImpacts {

// Active surface generations, inverse-map witness cells, per-generation material envelopes, and tightest safe hoisted
// mesoscale band limit across a prepared regional crater gather.
struct RegionalActiveGenerationTable {
    std::array<std::uint32_t, 16U> activeGenerations{};
    std::array<std::uint32_t, 16U> generationWitnessCells{};
    std::array<RegionalGenerationMaterialEnvelope, 16U> generationEnvelopes{};
    std::uint32_t generationCount = 0U;
    std::uint32_t hoistedBandLimit = 0U;
    bool valid = false;
};

} // namespace derivean::simulation::crustalImpacts
