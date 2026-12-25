#pragma once

#include "crustal-impacts/schema/ImpactCraterRecord.hpp"
#include "crustal-impacts/schema/ImpactFootprintScratch.hpp"

#include <cstdint>
#include <vector>

namespace derivean::simulation::columnImpacts {

// Reusable per-thread scratch workspace for polygon-quadrature basin excavation, accretion, shock-heat melt sheet
// distribution, and O'Neill through-lithosphere fracture footprint enumeration.
struct ColumnImpactApplicationWorkspace {
    crustalImpacts::ImpactFootprintScratch footprintScratch;
    std::vector<std::uint32_t> quadratureCells;
    std::vector<double> quadratureCellAreasSquareMeters;
    std::vector<double> quadratureElevationDeltasMeters;
    std::vector<std::uint32_t> accretionCells;
    std::vector<double> accretionWeights;
    std::vector<std::uint32_t> meltCells;
    std::vector<double> meltWeights;
    std::vector<std::uint32_t> fractureCells;
    std::vector<double> fractureCellUpdatedDamage;
    std::vector<std::uint32_t> fractureIncidentEdges;
    std::vector<std::uint8_t> fractureEdgeWasFractured;
    std::vector<crustalImpacts::ImpactCraterRecord> survivingMacroCraters;
};

} // namespace derivean::simulation::columnImpacts
