#include "stratigraphic-subgrid/fn/ComputeParentColumnNormalization.hpp"

#include "brittle-discontinuity/fn/ShellLatticePrimitives.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/HorizonConstituentBreakdown.hpp"
#include "stratigraphic-subgrid/fn/DisaggregateColumnStratigraphyWeights.hpp"
#include "stratigraphic-subgrid/fn/InternalSubgridConservationAudit.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <limits>
#include <numbers>

namespace derivean::engine::stratigraphicSubgrid {

namespace {

[[nodiscard]] double computeExactVoronoiCellSearchRadiusMeters(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                               std::uint32_t columnIndex, const glm::dvec3& centerUnit,
                                                               double radiusMeters, double columnAreaMeters,
                                                               double spacingMeters) noexcept {
    double maximumCornerChordMeters = 0.0;
    if (columnIndex < grid.cellPolygonVertexCounts.size() && columnIndex < grid.cellPolygonCornerDirections.size()) {
        const std::uint8_t vertexCount = std::min<std::uint8_t>(grid.cellPolygonVertexCounts[columnIndex], 6U);
        for (std::uint8_t vertexIndex = 0U; vertexIndex < vertexCount; ++vertexIndex) {
            const auto& rawCorner = grid.cellPolygonCornerDirections[columnIndex][vertexIndex];
            const glm::dvec3 cornerUnit = brittleDiscontinuity::normalizeDirectionOrFallback(
                glm::dvec3{rawCorner.coordinateX, rawCorner.coordinateY, rawCorner.coordinateZ}, centerUnit);
            maximumCornerChordMeters =
                std::max(maximumCornerChordMeters, glm::length(cornerUnit - centerUnit) * radiusMeters);
        }
    }
    if (maximumCornerChordMeters > 0.0) {
        return maximumCornerChordMeters * 1.06 + spacingMeters;
    }
    return 1.65 * std::sqrt(std::max(columnAreaMeters, 1.0) / std::numbers::pi) + spacingMeters;
}

} // namespace

ParentColumnNormalizationScaleTable computeParentColumnNormalizationScaleTable(
    const simulation::planetColumns::PlanetColumns& columns, std::uint32_t parentColumnIndex,
    double targetQuadratureSpacingMeters, std::uint64_t worldSeed,
    std::vector<StratigraphicSubgridCell>* outClosedPartitionCells) {
    ParentColumnNormalizationScaleTable table{};
    if (!columns.grid || parentColumnIndex >= columns.columnCount() ||
        parentColumnIndex >= columns.stratigraphy.activeUnitCount.size()) {
        return table;
    }

    const auto& grid = *columns.grid;
    const double radiusMeters =
        std::max(columns.parameters.referenceRadiusMeters, brittleDiscontinuity::minimumPlanetRadiusMeters);
    const double spacingMeters = std::max(targetQuadratureSpacingMeters, minimumSubgridCellSpacingMeters);
    const double columnArea = parentColumnIndex < grid.cellAreasSquareMeters.size()
                                  ? std::max(grid.cellAreasSquareMeters[parentColumnIndex], 1.0)
                                  : 1.0;
    const auto& rawDirection = grid.cellDirections[parentColumnIndex];
    const glm::dvec3 centerUnit = brittleDiscontinuity::normalizeDirectionOrFallback(
        glm::dvec3{rawDirection.coordinateX, rawDirection.coordinateY, rawDirection.coordinateZ},
        glm::dvec3{0.0, 1.0, 0.0});

    table.parentColumnIndex = parentColumnIndex;
    table.activeHorizonCount =
        std::min<std::uint32_t>(columns.stratigraphy.activeUnitCount[parentColumnIndex],
                                std::min<std::uint32_t>(static_cast<std::uint32_t>(columns.stratigraphy.layers.size()),
                                                        maximumSubgridHorizonsPerCell));
    table.quadratureSpacingMeters = spacingMeters;
    table.parentColumnAreaSquareMeters = columnArea;
    table.parentCharacteristicRadiusMeters = std::sqrt(columnArea / std::numbers::pi);
    table.parentElevationMeters =
        parentColumnIndex < columns.elevationMeters.size() ? columns.elevationMeters[parentColumnIndex] : 0.0;
    table.surfaceTemperatureKelvin = parentColumnIndex < columns.surfaceTemperatureKelvin.size()
                                         ? columns.surfaceTemperatureKelvin[parentColumnIndex]
                                         : 288.0;
    table.crustTemperatureKelvin = parentColumnIndex < columns.crustTemperatureKelvin.size()
                                       ? columns.crustTemperatureKelvin[parentColumnIndex]
                                       : 400.0;
    table.columnCenterUnitDirection = centerUnit;
    table.lagrangianColumnOriginDirection = computeLagrangianSubcellDirection(columns, parentColumnIndex, centerUnit);

    const double searchRadiusMeters = computeExactVoronoiCellSearchRadiusMeters(
        grid, parentColumnIndex, centerUnit, radiusMeters, columnArea, spacingMeters);
    const auto halfSteps =
        std::max<std::int32_t>(2, static_cast<std::int32_t>(std::ceil(searchRadiusMeters / spacingMeters)));
    const double searchRadiusSquared = (searchRadiusMeters + spacingMeters) * (searchRadiusMeters + spacingMeters);

    glm::dvec3 eastUnit{};
    glm::dvec3 northUnit{};
    glm::dvec3 upUnit{};
    const glm::dvec3 eastHint =
        std::abs(centerUnit.y) < 0.99 ? glm::dvec3{centerUnit.z, 0.0, -centerUnit.x} : glm::dvec3{1.0, 0.0, 0.0};
    brittleDiscontinuity::buildRightHandedTangentBasis(centerUnit, eastHint, eastUnit, northUnit, upUnit);

    struct CompactQuadraturePoint {
        glm::dvec3 lagrangianMaterialOriginDirection{0.0, 1.0, 0.0};
        double localElevationOffsetMeters = 0.0;
        double subcellAreaSquareMeters = 0.0;
    };

    const bool emitClosedCells = (outClosedPartitionCells != nullptr);
    std::vector<StratigraphicSubgridCell> closedCells;
    std::vector<CompactQuadraturePoint> compactPoints;
    std::uint32_t hintTriangle = std::numeric_limits<std::uint32_t>::max();
    for (std::int32_t rowOffset = -halfSteps; rowOffset <= halfSteps; ++rowOffset) {
        const double localNorth = static_cast<double>(rowOffset) * spacingMeters;
        for (std::int32_t columnOffset = -halfSteps; columnOffset <= halfSteps; ++columnOffset) {
            const double localEast = static_cast<double>(columnOffset) * spacingMeters;
            if (localEast * localEast + localNorth * localNorth > searchRadiusSquared) {
                continue;
            }
            const glm::dvec3 candidateDirection = brittleDiscontinuity::normalizeDirectionOrFallback(
                upUnit * radiusMeters + eastUnit * localEast + northUnit * localNorth, upUnit);
            const auto location = world::voronoiSphere::locateDelaunayBarycentricWithHint(
                grid, core::Vector3Double{candidateDirection.x, candidateDirection.y, candidateDirection.z},
                hintTriangle);
            if (location.nearestCellIndex != parentColumnIndex) {
                continue;
            }
            const glm::dvec3 lagrangianDirection =
                computeLagrangianSubcellDirection(columns, parentColumnIndex, candidateDirection);
            const double referenceElevation = detail::interpolateDelaunayColumnElevation(columns, location);
            if (emitClosedCells) {
                closedCells.push_back(StratigraphicSubgridCell{
                    .parentColumnIndex = parentColumnIndex,
                    .subcellAreaSquareMeters = spacingMeters * spacingMeters,
                    .worldUnitDirection = candidateDirection,
                    .lagrangianMaterialOriginDirection = lagrangianDirection,
                    .referenceElevationMeters = referenceElevation,
                    .activeHorizonCount = table.activeHorizonCount,
                });
            } else {
                compactPoints.push_back({lagrangianDirection, referenceElevation - table.parentElevationMeters,
                                         spacingMeters * spacingMeters});
            }
        }
    }
    if (emitClosedCells && closedCells.empty()) {
        closedCells.push_back(StratigraphicSubgridCell{
            .parentColumnIndex = parentColumnIndex,
            .subcellAreaSquareMeters = columnArea,
            .worldUnitDirection = centerUnit,
            .lagrangianMaterialOriginDirection = table.lagrangianColumnOriginDirection,
            .referenceElevationMeters = table.parentElevationMeters,
            .activeHorizonCount = table.activeHorizonCount,
        });
    } else if (!emitClosedCells && compactPoints.empty()) {
        compactPoints.push_back({table.lagrangianColumnOriginDirection, 0.0, columnArea});
    }
    const std::size_t memberCount = emitClosedCells ? closedCells.size() : compactPoints.size();
    std::vector<double> memberAreas(memberCount, 0.0);
    std::vector<std::uint32_t> memberIndices(emitClosedCells ? memberCount : 0U, 0U);
    for (std::size_t slot = 0U; slot < memberCount; ++slot) {
        memberAreas[slot] =
            emitClosedCells ? closedCells[slot].subcellAreaSquareMeters : compactPoints[slot].subcellAreaSquareMeters;
        if (emitClosedCells) {
            memberIndices[slot] = static_cast<std::uint32_t>(slot);
        }
    }
    const double rawAreaSum = detail::computeSubgridExactSum(memberAreas);
    if (rawAreaSum > 0.0) {
        const double areaScale = columnArea / rawAreaSum;
        for (std::size_t slot = 0U; slot < memberCount; ++slot) {
            memberAreas[slot] *= areaScale;
            if (emitClosedCells) {
                closedCells[slot].subcellAreaSquareMeters = memberAreas[slot];
            }
        }
    }
    const double normalizedAreaSum = detail::computeSubgridExactSum(memberAreas);
    const std::uint64_t effectiveSeed = worldSeed != 0U ? worldSeed : columns.parameters.seed;
    std::vector<DisaggregationSpatialWeights> memberWeights(memberCount);
    std::vector<double> scratchTerms(memberCount, 0.0);
    table.closedColumnAuditReport.verifiedColumnCount = 1U;
    table.closedColumnAuditReport.verifiedHorizonCount = table.activeHorizonCount;

    for (std::uint32_t unitIndex = 0U; unitIndex < table.activeHorizonCount; ++unitIndex) {
        auto parentUnit = simulation::columnStratigraphy::readStratigraphicHorizonUnit(columns.stratigraphy,
                                                                                       parentColumnIndex, unitIndex);
        simulation::columnStratigraphy::clampStratigraphicHorizonUnitInPlace(parentUnit);
        table.clampedParentUnits[unitIndex] = parentUnit;
        const double parentSilicate = parentUnit.maficSilicateMassPerAreaKilogramsPerSquareMeter +
                                      parentUnit.felsicSilicateMassPerAreaKilogramsPerSquareMeter;
        const double parentCoarse = parentUnit.coarseClasticMassPerAreaKilogramsPerSquareMeter;
        const double parentFine = parentUnit.fineClasticMassPerAreaKilogramsPerSquareMeter;
        table.maficSilicateShares[unitIndex] =
            parentSilicate > 0.0
                ? std::clamp(parentUnit.maficSilicateMassPerAreaKilogramsPerSquareMeter / parentSilicate, 0.0, 1.0)
                : 0.0;
        const std::array<double, disaggregationChannelCount> parentChannels{
            std::max(0.0, parentSilicate - (parentCoarse + parentFine)),
            parentCoarse,
            parentFine,
            parentUnit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter,
            parentUnit.evaporiteMassPerAreaKilogramsPerSquareMeter,
            parentUnit.surfaceIronMassPerAreaKilogramsPerSquareMeter,
            parentUnit.poreFluidMassPerAreaKilogramsPerSquareMeter,
        };
        const PreparedHorizonDisaggregationBasis basis = prepareHorizonDisaggregationBasis(
            parentUnit, table.lagrangianColumnOriginDirection, table.parentCharacteristicRadiusMeters, radiusMeters,
            unitIndex, effectiveSeed);
        for (std::size_t slot = 0U; slot < memberCount; ++slot) {
            memberWeights[slot] = emitClosedCells
                                      ? evaluateDisaggregatedHorizonWeightsWithBasis(
                                            basis, closedCells[slot].lagrangianMaterialOriginDirection,
                                            closedCells[slot].referenceElevationMeters - table.parentElevationMeters)
                                      : evaluateDisaggregatedHorizonWeightsWithBasis(
                                            basis, compactPoints[slot].lagrangianMaterialOriginDirection,
                                            compactPoints[slot].localElevationOffsetMeters);
        }
        for (std::size_t channel = 0U; channel < disaggregationChannelCount; ++channel) {
            for (std::size_t slot = 0U; slot < memberCount; ++slot) {
                scratchTerms[slot] = memberWeights[slot].channelWeights[channel] * memberAreas[slot];
            }
            const double weightedAreaSum = detail::computeSubgridExactSum(scratchTerms);
            table.channelScaleFactors[unitIndex][channel] =
                weightedAreaSum > 0.0 ? ((parentChannels[channel] * normalizedAreaSum) / weightedAreaSum) : 0.0;
        }
        if (emitClosedCells) {
            for (std::size_t slot = 0U; slot < memberCount; ++slot) {
                closedCells[slot].horizons[unitIndex] = assembleParentColumnHorizonFromWeights(
                    table, unitIndex, memberWeights[slot], &table.closedColumnAuditReport.hasSubpartitionViolation);
            }
            detail::auditDisaggregatedHorizonConservation(parentUnit, unitIndex, memberIndices, memberAreas, columnArea,
                                                          closedCells, scratchTerms, table.closedColumnAuditReport);
        } else {
            detail::auditDisaggregatedHorizonConservationFromWeights(parentUnit, table, unitIndex, memberWeights,
                                                                     memberAreas, columnArea, scratchTerms,
                                                                     table.closedColumnAuditReport);
        }
    }
    if (emitClosedCells) {
        *outClosedPartitionCells = std::move(closedCells);
    }
    return table;
}

} // namespace derivean::engine::stratigraphicSubgrid
