#include "stratigraphic-subgrid/fn/ConvertStratigraphicSubgridToMesoscale.hpp"

#include "brittle-discontinuity/fn/ShellLatticePrimitives.hpp"
#include "mesoscale-incision/fn/EvaluateHorizonMaterialProperties.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::stratigraphicSubgrid {

mesoscaleIncision::StratifiedHorizonProfile convertSubgridCellToHorizonProfile(
    const StratigraphicSubgridCell& cell, double surfaceReferenceElevationMeters, double beddingDipGradientEast,
    double beddingDipGradientNorth) noexcept {
    mesoscaleIncision::StratifiedHorizonProfile profile{};
    profile.beddingDipGradientEast = std::isfinite(beddingDipGradientEast) ? beddingDipGradientEast : 0.0;
    profile.beddingDipGradientNorth = std::isfinite(beddingDipGradientNorth) ? beddingDipGradientNorth : 0.0;

    const std::uint32_t boundedCount =
        std::min(cell.activeHorizonCount, mesoscaleIncision::maximumStratigraphicHorizonsPerColumn);
    double totalStackThicknessMeters = 0.0;
    std::uint32_t emittedCount = 0U;

    for (std::uint32_t unitIndex = 0U; unitIndex < boundedCount; ++unitIndex) {
        const StratigraphicSubgridHorizonUnit& source = cell.horizons[unitIndex];
        const double totalMafic = std::max(0.0, source.maficSilicateMassPerAreaKilogramsPerSquareMeter);
        const double totalFelsic = std::max(0.0, source.felsicSilicateMassPerAreaKilogramsPerSquareMeter);
        const double totalSilicate = totalMafic + totalFelsic;
        const double coarseClastic =
            std::min(std::max(0.0, source.coarseClasticMassPerAreaKilogramsPerSquareMeter), totalSilicate);
        const double fineClastic = std::min(std::max(0.0, source.fineClasticMassPerAreaKilogramsPerSquareMeter),
                                            std::max(0.0, totalSilicate - coarseClastic));
        const double crystallineSilicate = std::max(0.0, totalSilicate - (coarseClastic + fineClastic));
        const double crystallineShare = totalSilicate > 0.0 ? (crystallineSilicate / totalSilicate) : 0.0;

        mesoscaleIncision::StratifiedHorizonDescriptor descriptor{
            .maficSilicateMassPerAreaKilogramsPerSquareMeter = totalMafic * crystallineShare,
            .felsicSilicateMassPerAreaKilogramsPerSquareMeter = totalFelsic * crystallineShare,
            .coarseClasticMassPerAreaKilogramsPerSquareMeter = coarseClastic,
            .fineClasticMassPerAreaKilogramsPerSquareMeter = fineClastic,
            .carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter =
                std::max(0.0, source.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter),
            .evaporiteMassPerAreaKilogramsPerSquareMeter =
                std::max(0.0, source.evaporiteMassPerAreaKilogramsPerSquareMeter),
            .surfaceIronMassPerAreaKilogramsPerSquareMeter =
                std::max(0.0, source.surfaceIronMassPerAreaKilogramsPerSquareMeter),
            .poreFluidMassPerAreaKilogramsPerSquareMeter =
                std::max(0.0, source.poreFluid.carrierFluidMassPerAreaKilogramsPerSquareMeter),
            .porosityFraction = source.porosityFraction,
            .cementationFraction = source.cementationFraction,
            .brittleDamageFraction = source.brittleDamageFraction,
            .fabricCoherenceFraction = source.fabricCoherenceFraction,
            .fabricStrikeRadians = source.fabricStrikeRadians,
            .basalUnconformitySharpness = source.basalUnconformitySharpness,
        };
        const double thicknessMeters = mesoscaleIncision::computeStratifiedHorizonThicknessMeters(descriptor);
        if (!(thicknessMeters > 1.0e-5)) {
            continue;
        }
        profile.horizons[emittedCount++] = descriptor;
        totalStackThicknessMeters += thicknessMeters;
    }

    profile.horizonCount = emittedCount;
    profile.baseElevationMeters =
        (std::isfinite(surfaceReferenceElevationMeters) ? surfaceReferenceElevationMeters : 0.0) -
        totalStackThicknessMeters;
    return profile;
}

std::uint32_t locateNearestSubgridCellIndex(const StratigraphicInventorySubgrid& subgrid,
                                            const glm::dvec3& worldUnitDirection) noexcept {
    if (subgrid.gridSide == 0U || subgrid.cells.empty()) {
        return 0U;
    }
    const glm::dvec3 normalized =
        brittleDiscontinuity::normalizeDirectionOrFallback(worldUnitDirection, subgrid.centerOriginDirection);
    const glm::dvec3 offsetMeters = (normalized - subgrid.centerOriginDirection) * subgrid.planetRadiusMeters;
    const double halfSpanMeters = 0.5 * static_cast<double>(subgrid.gridSide - 1U) * subgrid.cellSpacingMeters;
    const double inverseSpacing = 1.0 / std::max(subgrid.cellSpacingMeters, 1.0);
    const double continuousColumn =
        (glm::dot(offsetMeters, subgrid.eastUnitDirection) + halfSpanMeters) * inverseSpacing;
    const double continuousRow = (glm::dot(offsetMeters, subgrid.northUnitDirection) + halfSpanMeters) * inverseSpacing;
    const auto columnIndex = static_cast<std::uint32_t>(
        std::clamp(std::lround(continuousColumn), 0L, static_cast<long>(subgrid.gridSide - 1U)));
    const auto rowIndex = static_cast<std::uint32_t>(
        std::clamp(std::lround(continuousRow), 0L, static_cast<long>(subgrid.gridSide - 1U)));
    const std::uint32_t cellIndex = rowIndex * subgrid.gridSide + columnIndex;
    return cellIndex < subgrid.cells.size() ? cellIndex : 0U;
}

} // namespace derivean::engine::stratigraphicSubgrid
