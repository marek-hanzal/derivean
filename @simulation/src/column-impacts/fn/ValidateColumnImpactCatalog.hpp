#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"

#include <cstddef>
#include <expected>
#include <string>

namespace derivean::simulation::columnImpacts {

[[nodiscard]] inline std::expected<void, std::string> validateCatalogStructureForEvolution(
    const planetColumns::PlanetColumns& columns) {
    if (!columns.grid || columns.columnCount() == 0U) {
        return std::unexpected("Column impacts evolution requires initialized PlanetColumns");
    }
    const std::size_t cellCount = columns.columnCount();
    const auto& catalog = columns.impactCraters;
    if (catalog.cellImpactFluencePerSquareKilometer.size() != cellCount ||
        catalog.cellImpactBurialDepthMeters.size() != cellCount ||
        catalog.cellImpactBurialFluenceFloor.size() != cellCount ||
        catalog.cellImpactBurialFluenceCeiling.size() != cellCount ||
        catalog.cellImpactDegradation.size() != cellCount || catalog.cellImpactHistoryTracks.size() != cellCount ||
        catalog.cellBakedImpactReliefMeters.size() != cellCount ||
        catalog.cellSurfaceGenerationId.size() != cellCount || catalog.cellMaterialOriginX.size() != cellCount ||
        catalog.cellMaterialOriginY.size() != cellCount || catalog.cellMaterialOriginZ.size() != cellCount ||
        (!catalog.cellMesoscaleBandFluencePerSquareKilometer.empty() &&
         catalog.cellMesoscaleBandFluencePerSquareKilometer.size() != cellCount) ||
        (!catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer.empty() &&
         catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer.size() != cellCount) ||
        (!catalog.cellMesoscaleBandHistoryTracks.empty() &&
         catalog.cellMesoscaleBandHistoryTracks.size() != cellCount)) {
        return std::unexpected("Column impacts catalog arrays do not match carrier VoronoiSphereGrid");
    }
    return {};
}

} // namespace derivean::simulation::columnImpacts
