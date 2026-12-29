#include "terrain-archetypes/fn/BuildPlanetArchetypeCatalog.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/BuildWorldArchetypeContext.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <numbers>
#include <vector>

namespace derivean::engine::terrainArchetypes {
namespace {

struct EvaluatedColumnSummary {
    ArchetypeIdentifier primaryIdentifier = ArchetypeIdentifier::Fallback;
    double representativeScore = 0.0;
    double elevationMeters = 0.0;
    double surfaceTemperatureKelvin = 0.0;
    double waterDepthMeters = 0.0;
    double surfaceLiquidFraction = 0.0;
    bool isFallback = true;
};

struct ScoredArchetypeCandidate {
    std::uint32_t columnIndex = 0U;
    double score = 0.0;
};

[[nodiscard]] double computeRepresentativeColumnScore(const WorldArchetypeContext& worldContext,
                                                      const RegionalArchetypeWeights& regionalWeights) noexcept {
    const double primaryWeight =
        static_cast<double>(regionalWeights.weights[archetypeIdentifierIndex(regionalWeights.primaryIdentifier)]);
    switch (regionalWeights.primaryIdentifier) {
    case ArchetypeIdentifier::MoltenSilicateOcean:
        return 2.0 * primaryWeight + detail::sanitizeClampedUnitDouble(worldContext.surfaceLiquidFraction) +
               std::max(0.0, detail::sanitizeFiniteDouble(worldContext.surfaceTemperatureKelvin, 0.0) -
                                 minimumMoltenSurfaceTemperatureKelvin) /
                   2'000.0;
    case ArchetypeIdentifier::LiquidWaterOcean:
        return 2.0 * primaryWeight +
               0.25 * std::log1p(detail::sanitizeNonNegativeDouble(worldContext.waterDepthMeters)) +
               0.35 * detail::sanitizeClampedUnitDouble(worldContext.surfaceIceFraction) +
               0.50 * detail::sanitizeClampedUnitDouble(worldContext.biogenicCarbonateFraction);
    case ArchetypeIdentifier::OrogenicFoldBelt:
        return 2.0 * primaryWeight +
               1.60 * std::clamp(detail::sanitizeFiniteDouble(worldContext.elevationMeters, 0.0) / 3'500.0, 0.0, 2.5) +
               0.85 * std::min(detail::sanitizeNonNegativeDouble(worldContext.localSlopeGradient) * 20.0, 2.0) +
               0.75 * std::clamp(detail::sanitizeNonNegativeDouble(worldContext.crustalTotalThicknessMeters) / 50'000.0,
                                 0.0, 1.5) +
               0.65 * detail::sanitizeClampedUnitDouble(worldContext.brittleDamage);
    case ArchetypeIdentifier::StratifiedFluvialIncision: {
        const double sedimentThicknessMeters =
            detail::sanitizeNonNegativeDouble(worldContext.coarseSiliciclasticThicknessMeters) +
            detail::sanitizeNonNegativeDouble(worldContext.fineSiliciclasticThicknessMeters) +
            detail::sanitizeNonNegativeDouble(worldContext.carbonateThicknessMeters);
        const double elevationScore =
            detail::evaluateHermiteSmoothStep(150.0, 1'100.0,
                                              detail::sanitizeFiniteDouble(worldContext.elevationMeters, 0.0)) *
            (1.0 - 0.35 * detail::evaluateHermiteSmoothStep(1'400.0, 2'000.0,
                                                            detail::sanitizeFiniteDouble(worldContext.elevationMeters,
                                                                                         0.0)));
        const double aridityRunoffScore =
            0.55 * std::clamp(detail::sanitizeNonNegativeDouble(worldContext.budykoAridityIndex) / 2.5, 0.0, 1.2) +
            0.45 * std::clamp(std::log1p(detail::sanitizeNonNegativeDouble(
                                  worldContext.runoffDischargeCubicMetersPerSecond)) /
                                  5.0,
                              0.0, 1.2);
        return 2.0 * primaryWeight + 1.45 * std::clamp(sedimentThicknessMeters / 220.0, 0.0, 1.8) +
               0.95 * detail::sanitizeClampedUnitDouble(worldContext.sedimentLithificationFraction) +
               0.85 * elevationScore + 0.65 * aridityRunoffScore;
    }
    case ArchetypeIdentifier::GlacialCryosphereTrough: {
        const double temperature =
            detail::sanitizeFiniteDouble(worldContext.surfaceTemperatureKelvin, defaultSurfaceTemperatureKelvin);
        const double elevation = detail::sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
        const double elevationScore = detail::evaluateHermiteSmoothStep(0.0, 450.0, elevation) *
                                      (1.0 - 0.35 * detail::evaluateHermiteSmoothStep(2'400.0, 3'600.0, elevation));
        const double snowScore = std::clamp(
            std::log1p(detail::sanitizeNonNegativeDouble(worldContext.snowMassKilogramsPerSquareMeter)) / 10.0, 0.0, 1.4);
        const double erosionScore =
            std::clamp(detail::sanitizeNonNegativeDouble(worldContext.glacialErosionDepthMeters) / 220.0, 0.0, 1.8);
        return 2.0 * primaryWeight + 1.50 * erosionScore +
               1.10 * detail::sanitizeClampedUnitDouble(worldContext.surfaceIceFraction) + 0.75 * snowScore +
               0.70 * (1.0 - detail::evaluateHermiteSmoothStep(238.0, 272.0, temperature)) + 0.55 * elevationScore;
    }
    case ArchetypeIdentifier::Fallback:
        return 2.0 * primaryWeight +
               std::min(std::abs(detail::sanitizeFiniteDouble(worldContext.elevationMeters, 0.0)) / 4'000.0, 1.0) +
               0.50 * std::min(detail::sanitizeNonNegativeDouble(worldContext.localSlopeGradient), 2.0);
    }
    return primaryWeight;
}

[[nodiscard]] std::vector<std::uint32_t> selectSpatiallySeparatedColumns(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::vector<ScoredArchetypeCandidate> candidates,
    std::size_t maximumCount) {
    std::ranges::sort(
        candidates, [](const ScoredArchetypeCandidate& left, const ScoredArchetypeCandidate& right) noexcept {
            return left.score != right.score ? (left.score > right.score) : (left.columnIndex < right.columnIndex);
        });

    const std::array<double, 3U> separationCosines{{
        std::cos(primaryPinSeparationDegrees * std::numbers::pi / 180.0),
        std::cos(secondaryPinSeparationDegrees * std::numbers::pi / 180.0),
        std::cos(tertiaryPinSeparationDegrees * std::numbers::pi / 180.0),
    }};

    std::vector<std::uint32_t> selectedColumns;
    selectedColumns.reserve(maximumCount);
    const auto isAlreadySelected = [&](std::uint32_t candidateIndex) noexcept {
        return std::ranges::find(selectedColumns, candidateIndex) != selectedColumns.end();
    };

    for (const double separationCosine : separationCosines) {
        if (selectedColumns.size() >= maximumCount) {
            break;
        }
        for (const ScoredArchetypeCandidate& candidate : candidates) {
            if (selectedColumns.size() >= maximumCount) {
                break;
            }
            if (isAlreadySelected(candidate.columnIndex)) {
                continue;
            }
            const core::Vector3Double& candidateDirection = grid.cellDirections[candidate.columnIndex];
            bool tooClose = false;
            for (const std::uint32_t chosenColumn : selectedColumns) {
                if (core::computeDotProduct(candidateDirection, grid.cellDirections[chosenColumn]) > separationCosine) {
                    tooClose = true;
                    break;
                }
            }
            if (!tooClose) {
                selectedColumns.push_back(candidate.columnIndex);
            }
        }
    }
    return selectedColumns;
}

} // namespace

PlanetArchetypeCatalog buildPlanetArchetypeCatalog(const simulation::planetColumns::PlanetColumns& columns,
                                                   const LiveArchetypeEvents& liveEvents,
                                                   const ArchetypeDebugSettings& debugSettings,
                                                   core::WorkQueue* workQueue) {
    PlanetArchetypeCatalog catalog{};
    catalog.revision = columns.revision;
    for (const ArchetypeIdentifier identifier : orderedArchetypeIdentifiers) {
        catalog.summaries[archetypeIdentifierIndex(identifier)].identifier = identifier;
    }

    if (!columns.grid || columns.columnCount() == 0U ||
        columns.grid->cellDirections.size() < static_cast<std::size_t>(columns.columnCount())) {
        return catalog;
    }

    const auto& grid = *columns.grid;
    const std::uint32_t totalColumnCount = columns.columnCount();
    catalog.totalColumnCount = totalColumnCount;

    std::vector<EvaluatedColumnSummary> columnSummaries(totalColumnCount);
    const auto evaluateColumn = [&](std::size_t index) {
        const auto columnIndex = static_cast<std::uint32_t>(index);
        const WorldArchetypeContext context =
            buildWorldArchetypeContextFromPlanetColumn(columns, columnIndex, liveEvents);
        const RegionalArchetypeWeights weights = evaluateRegionalArchetype(context, debugSettings);
        columnSummaries[index] = EvaluatedColumnSummary{
            .primaryIdentifier = weights.primaryIdentifier,
            .representativeScore = computeRepresentativeColumnScore(context, weights),
            .elevationMeters = context.elevationMeters,
            .surfaceTemperatureKelvin = context.surfaceTemperatureKelvin,
            .waterDepthMeters = context.waterDepthMeters,
            .surfaceLiquidFraction = context.surfaceLiquidFraction,
            .isFallback = weights.isFallback,
        };
    };

    if (workQueue != nullptr) {
        workQueue->runBatch(static_cast<std::size_t>(totalColumnCount), evaluateColumn);
    } else {
        for (std::uint32_t columnIndex = 0U; columnIndex < totalColumnCount; ++columnIndex) {
            evaluateColumn(static_cast<std::size_t>(columnIndex));
        }
    }

    std::array<std::vector<ScoredArchetypeCandidate>, archetypeIdentifierCount> candidatesByArchetype{};
    for (std::uint32_t columnIndex = 0U; columnIndex < totalColumnCount; ++columnIndex) {
        const EvaluatedColumnSummary& summary = columnSummaries[columnIndex];
        const std::size_t archetypeSlot = archetypeIdentifierIndex(summary.primaryIdentifier);
        ++catalog.summaries[archetypeSlot].columnCount;
        if (summary.isFallback) {
            ++catalog.fallbackColumnCount;
        }
        candidatesByArchetype[archetypeSlot].push_back(ScoredArchetypeCandidate{
            .columnIndex = columnIndex,
            .score = summary.representativeScore,
        });
    }

    const double inverseColumnCount = 1.0 / static_cast<double>(totalColumnCount);
    catalog.fallbackCoverageFraction = static_cast<double>(catalog.fallbackColumnCount) * inverseColumnCount;

    for (const ArchetypeIdentifier identifier : orderedArchetypeIdentifiers) {
        const std::size_t archetypeSlot = archetypeIdentifierIndex(identifier);
        PlanetArchetypeSummary& archetypeSummary = catalog.summaries[archetypeSlot];
        archetypeSummary.coverageFraction = static_cast<double>(archetypeSummary.columnCount) * inverseColumnCount;
        if (candidatesByArchetype[archetypeSlot].empty()) {
            continue;
        }

        const std::vector<std::uint32_t> selectedColumns = selectSpatiallySeparatedColumns(
            grid, std::move(candidatesByArchetype[archetypeSlot]), maximumPinsPerArchetype);
        archetypeSummary.pinCount = static_cast<std::uint32_t>(selectedColumns.size());

        for (const std::uint32_t columnIndex : selectedColumns) {
            const EvaluatedColumnSummary& summary = columnSummaries[columnIndex];
            const core::Vector3Double unitDirection =
                detail::sanitizeUnitDirectionVector(grid.cellDirections[columnIndex]);
            const auto geographic = simulation::sphere::computeGeographicCoordinatesDegrees(
                {unitDirection.coordinateX, unitDirection.coordinateY, unitDirection.coordinateZ});
            catalog.pins.push_back(PlanetArchetypePin{
                .stableIdentifier = std::format("{}-{}", archetypeIdentifierStableKey(identifier), columnIndex),
                .identifier = identifier,
                .columnIndex = columnIndex,
                .unitDirection = unitDirection,
                .latitudeDegrees = geographic.latitudeDegrees,
                .longitudeDegrees = geographic.longitudeDegrees,
                .elevationMeters = summary.elevationMeters,
                .surfaceTemperatureKelvin = summary.surfaceTemperatureKelvin,
                .waterDepthMeters = summary.waterDepthMeters,
                .surfaceLiquidFraction = summary.surfaceLiquidFraction,
                .isFallback = summary.isFallback,
            });
        }
    }

    return catalog;
}

} // namespace derivean::engine::terrainArchetypes
