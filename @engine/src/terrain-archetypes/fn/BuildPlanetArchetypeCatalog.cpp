#include "terrain-archetypes/fn/BuildPlanetArchetypeCatalog.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "string-identifier/fn/StringIdentifierOperations.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/BuildWorldArchetypeContext.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/InternalArchetypeCatalogScoring.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalElevationAboveSeaLevel.hpp"
#include "terrain-archetypes/fn/InternalSeaLevelReference.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include "work-queue/service/WorkQueue.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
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

    const double seaLevelReferenceMeters = detail::computePlanetColumnsSeaLevelReferenceMeters(columns, workQueue);
    std::vector<EvaluatedColumnSummary> columnSummaries(totalColumnCount);
    const auto evaluateColumn = [&](std::size_t index) {
        const auto columnIndex = static_cast<std::uint32_t>(index);
        const WorldArchetypeContext context =
            buildWorldArchetypeContextFromPlanetColumn(columns, columnIndex, liveEvents, seaLevelReferenceMeters);
        const RegionalArchetypeWeights weights = evaluateRegionalArchetype(context, debugSettings);
        columnSummaries[index] = EvaluatedColumnSummary{
            .primaryIdentifier = weights.primaryIdentifier,
            .representativeScore = detail::computeRepresentativeColumnScore(context, weights),
            .elevationMeters = detail::computeElevationAboveSeaLevelMeters(context),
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
                .stableIdentifier = stringIdentifier::combineStringIdentifierWithInteger(
                    archetypeIdentifierStringIdentifier(identifier), columnIndex),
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
