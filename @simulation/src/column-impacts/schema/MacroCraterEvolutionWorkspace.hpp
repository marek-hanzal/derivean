#pragma once

#include "column-impacts/schema/ScoredMacroCraterEntry.hpp"
#include "crustal-impacts/schema/ImpactCraterRecord.hpp"

#include <cstdint>
#include <vector>

namespace derivean::simulation::columnImpacts::detail {

struct MacroCraterEvolutionWorkspace {
    std::vector<crustalImpacts::ImpactCraterRecord> evolvedRecords;
    std::vector<std::uint8_t> survivedFlags;
    std::vector<ScoredMacroCraterEntry> scoredEntries;
    std::vector<double> cellBurialDeltaMeters;
    std::vector<double> cellOpticalDelta;
    std::vector<std::uint32_t> cellTouchStamp;
    std::vector<std::uint32_t> touchedCells;
    std::uint32_t currentTouchStamp = 0U;
};

} // namespace derivean::simulation::columnImpacts::detail
