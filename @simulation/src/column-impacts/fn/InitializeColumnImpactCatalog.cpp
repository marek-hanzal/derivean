#include "column-impacts/fn/EvolveColumnImpacts.hpp"

#include "column-impacts/fn/SampleColumnImpactProperties.hpp"

#include <cstdint>
#include <vector>

namespace derivean::simulation::columnImpacts {

void initializeColumnImpactCatalog(planetColumns::PlanetColumns& columns) noexcept {
    if (!columns.grid || columns.columnCount() == 0U) {
        return;
    }
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = grid.totalCellCount;
    auto& catalog = columns.impactCraters;
    catalog.bombardmentSeed = columns.parameters.seed;
    catalog.referenceGravityMetersPerSecondSquared = columns.parameters.surfaceGravityMetersPerSecondSquared;
    catalog.cellImpactFluencePerSquareKilometer.assign(cellCount, 0.0F);
    catalog.cellImpactBurialDepthMeters.assign(cellCount, 0.0F);
    catalog.cellImpactBurialFluenceFloor.assign(cellCount, 0.0F);
    catalog.cellImpactBurialFluenceCeiling.assign(cellCount, 0.0F);
    catalog.cellImpactDegradation.assign(cellCount, 0.0F);
    catalog.cellImpactHistoryTracks.assign(cellCount, crustalImpacts::CellImpactHistoryTrack{});
    catalog.cellMesoscaleBandFluencePerSquareKilometer.assign(cellCount, {});
    catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer.assign(cellCount, 0.0F);
    catalog.cellMesoscaleBandHistoryTracks.assign(cellCount, {});
    catalog.cellBakedImpactReliefMeters.assign(cellCount, 0.0F);
    catalog.cellSurfaceGenerationId.resize(cellCount);
    catalog.cellMaterialOriginX.resize(cellCount);
    catalog.cellMaterialOriginY.resize(cellCount);
    catalog.cellMaterialOriginZ.resize(cellCount);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double competence = computeColumnSolidCrustCompetence(columns, cellIndex);
        catalog.cellSurfaceGenerationId[cellIndex] = competence > 0.0 ? 0U : 1U;
        const auto& direction = grid.cellDirections[cellIndex];
        catalog.cellMaterialOriginX[cellIndex] = static_cast<float>(direction.coordinateX);
        catalog.cellMaterialOriginY[cellIndex] = static_cast<float>(direction.coordinateY);
        catalog.cellMaterialOriginZ[cellIndex] = static_cast<float>(direction.coordinateZ);
    }
}

std::vector<std::int64_t> listExactBolideArrivalWholeSeconds(const planetColumns::PlanetColumns& columns,
                                                             const time::PhysicalInterval& interval) {
    const auto events = generateColumnBolideEventsInInterval(columns, interval);
    std::vector<std::int64_t> arrivalWholeSeconds;
    arrivalWholeSeconds.reserve(events.size());
    for (const auto& event : events) {
        if (arrivalWholeSeconds.empty() || arrivalWholeSeconds.back() != event.impactWholeSeconds) {
            arrivalWholeSeconds.push_back(event.impactWholeSeconds);
        }
    }
    return arrivalWholeSeconds;
}

} // namespace derivean::simulation::columnImpacts
