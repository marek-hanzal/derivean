#include "planetary-autopsy/PlanetaryArtifactDetectors.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-view/fn/ReadColumnStratigraphyBorehole.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <string>

namespace derivean::engine::test::planetaryAutopsy::detail {
namespace {

[[nodiscard]] const char* describeLithologyName(
    simulation::columnStratigraphy::HorizonDominantLithology lithology) noexcept {
    using simulation::columnStratigraphy::HorizonDominantLithology;
    switch (lithology) {
    case HorizonDominantLithology::CrystallineMafic:
        return "CrystallineMafic";
    case HorizonDominantLithology::CrystallineFelsic:
        return "CrystallineFelsic";
    case HorizonDominantLithology::CoarseClastic:
        return "CoarseClastic";
    case HorizonDominantLithology::FineClastic:
        return "FineClastic";
    case HorizonDominantLithology::Carbonate:
        return "Carbonate";
    case HorizonDominantLithology::Evaporite:
        return "Evaporite";
    case HorizonDominantLithology::MetallicIron:
        return "MetallicIron";
    case HorizonDominantLithology::Empty:
        return "Empty";
    }
    return "Empty";
}

[[nodiscard]] std::string formatBoreholeSummary(const simulation::planetColumns::PlanetColumns& columns,
                                                std::uint32_t columnIndex) {
    const auto borehole = planetView::readColumnStratigraphyBorehole(columns, columnIndex);
    char headerBuffer[192]{};
    std::snprintf(headerBuffer, sizeof(headerBuffer), "units=%zu totalThickness=%.1fkm [",
                  borehole.unitsSurfaceToMoho.size(), borehole.totalThicknessMeters * 1.0e-3);
    std::string summary(headerBuffer);
    const std::size_t displayedUnits = std::min<std::size_t>(borehole.unitsSurfaceToMoho.size(), 4U);
    for (std::size_t unitOffset = 0U; unitOffset < displayedUnits; ++unitOffset) {
        const auto& unit = borehole.unitsSurfaceToMoho[unitOffset];
        char unitBuffer[192]{};
        std::snprintf(unitBuffer, sizeof(unitBuffer), "%s%s(%.2fkm,porosity=%.2f,damage=%.2f,time=%.2fGyr)",
                      unitOffset > 0U ? "; " : "", describeLithologyName(unit.dominantLithology),
                      unit.bulkThicknessMeters * 1.0e-3, unit.porosityFraction, unit.brittleDamageFraction,
                      unit.depositionTimeGigayears);
        summary += unitBuffer;
    }
    if (borehole.unitsSurfaceToMoho.size() > displayedUnits) {
        summary += "; ...";
    }
    summary += ']';
    return summary;
}

} // namespace

void populateIsolatedSpikeAuditWithBorehole(const simulation::planetColumns::PlanetColumns& columns,
                                            RadialStampAndSpikeMetrics& metricsInOut) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    double worstScore = -1.0;
    std::uint32_t worstCellIndex = 0U;
    double worstNeighborDeltaMeters = 0.0;

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double cellElevation = columns.elevationMeters[cellIndex];
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        if (neighborCount == 0U) {
            continue;
        }
        double neighborMean = 0.0;
        double minimumNeighborDelta = 1.0e9;
        double maximumNeighborDelta = -1.0e9;
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const auto& edge = grid.edges[grid.cellIncidentEdgeIndices[cellIndex][slot]];
            const std::uint32_t neighbor =
                edge.firstCellIndex == cellIndex ? edge.secondCellIndex : edge.firstCellIndex;
            const double neighborElevation = neighbor < cellCount ? columns.elevationMeters[neighbor] : cellElevation;
            neighborMean += neighborElevation;
            const double signedDifference = cellElevation - neighborElevation;
            minimumNeighborDelta = std::min(minimumNeighborDelta, signedDifference);
            maximumNeighborDelta = std::max(maximumNeighborDelta, signedDifference);
        }
        neighborMean /= static_cast<double>(neighborCount);
        double neighborVariance = 0.0;
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const auto& edge = grid.edges[grid.cellIncidentEdgeIndices[cellIndex][slot]];
            const std::uint32_t neighbor =
                edge.firstCellIndex == cellIndex ? edge.secondCellIndex : edge.firstCellIndex;
            const double delta =
                (neighbor < cellCount ? columns.elevationMeters[neighbor] : cellElevation) - neighborMean;
            neighborVariance += delta * delta;
        }
        const double neighborStandardDeviation = std::sqrt(neighborVariance / static_cast<double>(neighborCount));
        const double centerDelta = cellElevation - neighborMean;
        const bool isStrictPeak = minimumNeighborDelta > 800.0;
        const bool isStrictPit = maximumNeighborDelta < -800.0;
        if ((isStrictPeak || isStrictPit) && std::abs(centerDelta) > 1'200.0 &&
            std::abs(centerDelta) > 3.5 * std::max(neighborStandardDeviation, 150.0)) {
            ++metricsInOut.isolatedSpikeCount;
        }
        const double outlierScore = std::abs(centerDelta) / std::max(neighborStandardDeviation, 200.0);
        if (outlierScore > worstScore) {
            worstScore = outlierScore;
            worstCellIndex = cellIndex;
            worstNeighborDeltaMeters = centerDelta;
        }
    }

    const auto geographic =
        simulation::sphere::computeGeographicCoordinatesDegrees(grid.cellDirections[worstCellIndex]);
    metricsInOut.worstSpikeColumnIndex = worstCellIndex;
    metricsInOut.worstSpikeLatitudeDegrees = geographic.latitudeDegrees;
    metricsInOut.worstSpikeLongitudeDegrees = geographic.longitudeDegrees;
    metricsInOut.worstSpikeElevationMeters = columns.elevationMeters[worstCellIndex];
    metricsInOut.worstSpikeNeighborDeltaMeters = worstNeighborDeltaMeters;
    metricsInOut.worstSpikeBoreholeSummary = formatBoreholeSummary(columns, worstCellIndex);
}

} // namespace derivean::engine::test::planetaryAutopsy::detail
