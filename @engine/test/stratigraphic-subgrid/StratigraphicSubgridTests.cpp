// Cohesive continuous stratigraphic subgrid regression suite (255 lines): verifies parent-column mass conservation,
// coarsening ratio, 1T==4T determinism, and Lagrangian column invariance.
#include "stratigraphic-subgrid/StratigraphicSubgridTests.hpp"

#include "arithmetic/fn/ExactSum.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "stratigraphic-subgrid/StratigraphicSubgridTestFixture.hpp"
#include "stratigraphic-subgrid/fn/ComputeParentColumnNormalization.hpp"
#include "stratigraphic-subgrid/fn/DisaggregateColumnStratigraphyWeights.hpp"
#include "stratigraphic-subgrid/fn/EvaluateContinuousStratigraphicCell.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <numbers>
#include <unordered_map>
#include <vector>

namespace derivean::engine::test {

[[nodiscard]] bool verifyStratigraphicWindowInvarianceAndMultiLevelCoverage();

namespace {

using namespace derivean::engine::stratigraphicSubgrid;
using namespace derivean::simulation::columnStratigraphy;
using namespace derivean::simulation::planetColumns;

[[nodiscard]] double computeExactDoubleSum(const std::vector<double>& values) noexcept {
    double sum = 0.0;
    double residual = 0.0;
    for (const double value : values) {
        const auto [nextSum, roundingError] = core::exactSum(sum, value);
        sum = nextSum;
        residual += roundingError;
    }
    return sum + residual;
}

[[nodiscard]] bool verifyClosedPartitionConservationAndDeterminism() {
    const PlanetColumns columns = detail::buildMultiHorizonStratifiedColumnsFixture();
    const std::array<std::uint32_t, 4U> targetColumns{12U, 45U, 128U, 210U};

    core::WorkQueue fourThreadQueue(4U);
    std::array<ParentColumnNormalizationScaleTable, 4U> singleThreadTables{};
    std::array<std::vector<StratigraphicSubgridCell>, 4U> singleThreadCells{};
    std::array<ParentColumnNormalizationScaleTable, 4U> fourThreadTables{};
    std::array<std::vector<StratigraphicSubgridCell>, 4U> fourThreadCells{};
    for (std::size_t index = 0U; index < targetColumns.size(); ++index) {
        singleThreadTables[index] = computeParentColumnNormalizationScaleTable(columns, targetColumns[index], 8'000.0,
                                                                               9001U, &singleThreadCells[index]);
    }
    fourThreadQueue.runBatch(targetColumns.size(), [&](std::size_t index) {
        fourThreadTables[index] = computeParentColumnNormalizationScaleTable(columns, targetColumns[index], 8'000.0,
                                                                             9001U, &fourThreadCells[index]);
    });

    std::size_t totalSingleCells = 0U;
    std::size_t totalFourCells = 0U;
    double maximumSolidAuditError = 0.0;
    double maximumFluidAuditError = 0.0;
    bool hasNegativeViolation = false;
    bool hasSubpartitionViolation = false;
    for (std::size_t index = 0U; index < targetColumns.size(); ++index) {
        totalSingleCells += singleThreadCells[index].size();
        totalFourCells += fourThreadCells[index].size();
        const auto& report = singleThreadTables[index].closedColumnAuditReport;
        maximumSolidAuditError = std::max(maximumSolidAuditError, report.maximumSolidConstituentRelativeError);
        maximumFluidAuditError = std::max(maximumFluidAuditError, report.maximumPoreFluidRelativeError);
        hasNegativeViolation = hasNegativeViolation || report.hasNegativeMassViolation;
        hasSubpartitionViolation = hasSubpartitionViolation || report.hasSubpartitionViolation;
    }

    if (totalSingleCells < 40U || totalSingleCells != totalFourCells || hasNegativeViolation ||
        hasSubpartitionViolation || !(maximumSolidAuditError < 1.0e-13) || !(maximumFluidAuditError < 1.0e-13)) {
        std::printf("[StratigraphicSubgrid] FAIL: closed partition report solidErr=%.3e fluidErr=%.3e neg=%d sub=%d\n",
                    maximumSolidAuditError, maximumFluidAuditError, hasNegativeViolation ? 1 : 0,
                    hasSubpartitionViolation ? 1 : 0);
        return false;
    }

    // Independently verify sum_{i in sub(C)} m_{c,u,i} A_i == M_{c,u,C} A_C and non-trivial spatial variation.
    double independentMaximumError = 0.0;
    double maximumCoarseRatio = 1.0;
    for (std::size_t slotIndex = 0U; slotIndex < targetColumns.size(); ++slotIndex) {
        const std::uint32_t columnIndex = targetColumns[slotIndex];
        const double parentArea = columns.grid->cellAreasSquareMeters[columnIndex];
        for (std::uint32_t unitIndex = 0U; unitIndex < 5U; ++unitIndex) {
            const StratigraphicHorizonUnit parentUnit =
                readStratigraphicHorizonUnit(columns.stratigraphy, columnIndex, unitIndex);
            std::array<std::vector<double>, 8U> massTerms{};
            double minimumCoarse = 1.0e30;
            double maximumCoarse = 0.0;
            for (const auto& cell : singleThreadCells[slotIndex]) {
                const auto& horizon = cell.horizons[unitIndex];
                const double area = cell.subcellAreaSquareMeters;
                massTerms[0U].push_back(horizon.maficSilicateMassPerAreaKilogramsPerSquareMeter * area);
                massTerms[1U].push_back(horizon.felsicSilicateMassPerAreaKilogramsPerSquareMeter * area);
                massTerms[2U].push_back(horizon.coarseClasticMassPerAreaKilogramsPerSquareMeter * area);
                massTerms[3U].push_back(horizon.fineClasticMassPerAreaKilogramsPerSquareMeter * area);
                massTerms[4U].push_back(horizon.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter * area);
                massTerms[5U].push_back(horizon.evaporiteMassPerAreaKilogramsPerSquareMeter * area);
                massTerms[6U].push_back(horizon.surfaceIronMassPerAreaKilogramsPerSquareMeter * area);
                massTerms[7U].push_back(horizon.poreFluid.carrierFluidMassPerAreaKilogramsPerSquareMeter * area);
                if (unitIndex == 2U) {
                    minimumCoarse = std::min(minimumCoarse, horizon.coarseClasticMassPerAreaKilogramsPerSquareMeter);
                    maximumCoarse = std::max(maximumCoarse, horizon.coarseClasticMassPerAreaKilogramsPerSquareMeter);
                }
            }
            if (unitIndex == 2U && minimumCoarse > 0.0) {
                maximumCoarseRatio = std::max(maximumCoarseRatio, maximumCoarse / minimumCoarse);
            }
            const std::array<double, 8U> expectedDensities{
                parentUnit.maficSilicateMassPerAreaKilogramsPerSquareMeter,
                parentUnit.felsicSilicateMassPerAreaKilogramsPerSquareMeter,
                parentUnit.coarseClasticMassPerAreaKilogramsPerSquareMeter,
                parentUnit.fineClasticMassPerAreaKilogramsPerSquareMeter,
                parentUnit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter,
                parentUnit.evaporiteMassPerAreaKilogramsPerSquareMeter,
                parentUnit.surfaceIronMassPerAreaKilogramsPerSquareMeter,
                parentUnit.poreFluidMassPerAreaKilogramsPerSquareMeter,
            };
            for (std::size_t channelSlot = 0U; channelSlot < 8U; ++channelSlot) {
                const double expectedMass = expectedDensities[channelSlot] * parentArea;
                if (expectedMass > 0.0) {
                    const double actualMass = computeExactDoubleSum(massTerms[channelSlot]);
                    independentMaximumError =
                        std::max(independentMaximumError, std::abs(actualMass - expectedMass) / expectedMass);
                }
            }
        }
    }

    // 1T == 4T bitwise determinism check across continuous stratigraphic evaluation on a regional probe grid.
    const glm::dvec3 windowCenter = glm::normalize(glm::dvec3{0.6, 0.7, 0.35});
    const glm::dvec3 eastAxis = glm::normalize(glm::cross(glm::dvec3{0.0, 1.0, 0.0}, windowCenter));
    const glm::dvec3 northAxis = glm::normalize(glm::cross(windowCenter, eastAxis));
    const double radiusMeters = columns.parameters.referenceRadiusMeters;
    constexpr std::size_t probeGridSide = 17U;
    std::vector<glm::dvec3> probeDirections;
    probeDirections.reserve(probeGridSide * probeGridSide);
    std::unordered_map<std::uint32_t, ParentColumnNormalizationScaleTable> scaleTableCache;
    std::uint32_t locationHint = std::numeric_limits<std::uint32_t>::max();
    double maximumWeightAuditError = 0.0;
    for (std::size_t row = 0U; row < probeGridSide; ++row) {
        const double northMeters = (static_cast<double>(row) - 8.0) * 2'000.0;
        for (std::size_t column = 0U; column < probeGridSide; ++column) {
            const double eastMeters = (static_cast<double>(column) - 8.0) * 2'000.0;
            const glm::dvec3 direction =
                glm::normalize(windowCenter * radiusMeters + eastAxis * eastMeters + northAxis * northMeters);
            probeDirections.push_back(direction);
            const auto location = world::voronoiSphere::locateDelaunayBarycentricWithHint(
                *columns.grid, core::Vector3Double{direction.x, direction.y, direction.z}, locationHint);
            for (const std::uint32_t vertexColumn : location.vertexCellIndices) {
                if (scaleTableCache.find(vertexColumn) == scaleTableCache.end()) {
                    const ParentColumnNormalizationScaleTable table =
                        computeParentColumnNormalizationScaleTable(columns, vertexColumn, 2'000.0, defaultSubgridSeed);
                    maximumWeightAuditError = std::max(
                        maximumWeightAuditError, table.closedColumnAuditReport.maximumSolidConstituentRelativeError);
                    scaleTableCache.emplace(vertexColumn, table);
                }
            }
        }
    }
    const auto evaluateProbeCell = [&](const glm::dvec3& direction) -> StratigraphicSubgridCell {
        std::uint32_t hint = std::numeric_limits<std::uint32_t>::max();
        const auto location = world::voronoiSphere::locateDelaunayBarycentricWithHint(
            *columns.grid, core::Vector3Double{direction.x, direction.y, direction.z}, hint);
        const std::array<const ParentColumnNormalizationScaleTable*, 3U> tables{
            &scaleTableCache.at(location.vertexCellIndices[0U]),
            &scaleTableCache.at(location.vertexCellIndices[1U]),
            &scaleTableCache.at(location.vertexCellIndices[2U]),
        };
        const glm::dvec3 lagrangianDirection =
            computeLagrangianSubcellDirection(columns, location.nearestCellIndex, direction);
        const double referenceElevation =
            location.barycentricWeights[0U] * columns.elevationMeters[location.vertexCellIndices[0U]] +
            location.barycentricWeights[1U] * columns.elevationMeters[location.vertexCellIndices[1U]] +
            location.barycentricWeights[2U] * columns.elevationMeters[location.vertexCellIndices[2U]];
        return evaluateContinuousStratigraphicSubgridCell(columns, tables, location.vertexCellIndices,
                                                          location.barycentricWeights, direction, lagrangianDirection,
                                                          referenceElevation, radiusMeters, defaultSubgridSeed);
    };
    std::vector<StratigraphicSubgridCell> regionalOneThread(probeDirections.size());
    for (std::size_t index = 0U; index < probeDirections.size(); ++index) {
        regionalOneThread[index] = evaluateProbeCell(probeDirections[index]);
    }
    std::vector<StratigraphicSubgridCell> regionalFourThread(probeDirections.size());
    fourThreadQueue.runBatch(probeDirections.size(), [&](std::size_t index) {
        regionalFourThread[index] = evaluateProbeCell(probeDirections[index]);
    });
    bool bitwiseIdentical = true;
    for (std::size_t index = 0U; index < regionalOneThread.size() && bitwiseIdentical; ++index) {
        for (std::uint32_t unitIndex = 0U; unitIndex < 5U; ++unitIndex) {
            const auto& left = regionalOneThread[index].horizons[unitIndex];
            const auto& right = regionalFourThread[index].horizons[unitIndex];
            if (std::bit_cast<std::uint64_t>(left.coarseClasticMassPerAreaKilogramsPerSquareMeter) !=
                    std::bit_cast<std::uint64_t>(right.coarseClasticMassPerAreaKilogramsPerSquareMeter) ||
                std::bit_cast<std::uint64_t>(left.poreFluid.carrierFluidMassPerAreaKilogramsPerSquareMeter) !=
                    std::bit_cast<std::uint64_t>(right.poreFluid.carrierFluidMassPerAreaKilogramsPerSquareMeter)) {
                bitwiseIdentical = false;
                break;
            }
        }
    }

    // Lagrangian plate-translation coherence: geodesic plate translation carrying cellMaterialOrigin
    // leaves co-translated Lagrangian coordinates invariant within float32 origin precision (< 1e-6).
    PlanetColumns rotatedColumns = columns;
    const std::uint32_t testColumn = 12U;
    const auto& rawCenter = columns.grid->cellDirections[testColumn];
    const glm::dvec3 originalCenter =
        glm::normalize(glm::dvec3{rawCenter.coordinateX, rawCenter.coordinateY, rawCenter.coordinateZ});
    const glm::dvec3 originalProbe = glm::normalize(originalCenter + glm::dvec3{0.004, -0.002, 0.003});
    const double angleRadians = 15.0 * (std::numbers::pi / 180.0);
    const glm::dvec3 geodesicAxis = glm::normalize(glm::cross(originalCenter, glm::dvec3{0.0, 1.0, 0.0}));
    const auto translateAlongGeodesic = [&](const glm::dvec3& vector) noexcept -> glm::dvec3 {
        const double cosineAngle = std::cos(angleRadians);
        const double sineAngle = std::sin(angleRadians);
        return vector * cosineAngle + glm::cross(geodesicAxis, vector) * sineAngle +
               geodesicAxis * glm::dot(geodesicAxis, vector) * (1.0 - cosineAngle);
    };
    const glm::dvec3 shiftedOrigin = translateAlongGeodesic(originalCenter);
    rotatedColumns.impactCraters.cellMaterialOriginX[testColumn] = static_cast<float>(shiftedOrigin.x);
    rotatedColumns.impactCraters.cellMaterialOriginY[testColumn] = static_cast<float>(shiftedOrigin.y);
    rotatedColumns.impactCraters.cellMaterialOriginZ[testColumn] = static_cast<float>(shiftedOrigin.z);
    const glm::dvec3 mappedProbe = computeLagrangianSubcellDirection(rotatedColumns, testColumn, originalProbe);
    const double lagrangianTransportError = glm::length(mappedProbe - translateAlongGeodesic(originalProbe));

    if (!(independentMaximumError < 1.0e-13 && maximumCoarseRatio > 1.25 && bitwiseIdentical &&
          lagrangianTransportError < 1.0e-6 && maximumWeightAuditError < 1.0e-13)) {
        std::printf("[StratigraphicSubgrid] FAIL: indepErr=%.3e ratio=%.2f bitwise=%d lagrErr=%.3e\n",
                    independentMaximumError, maximumCoarseRatio, bitwiseIdentical ? 1 : 0, lagrangianTransportError);
        return false;
    }
    std::printf("[stratigraphic-subgrid] indepErr=%.3e coarseRatio=%.2fx 1T==4T=1 lagrErr=%.3e PASS\n",
                independentMaximumError, maximumCoarseRatio, lagrangianTransportError);
    return true;
}

} // namespace

bool checkStratigraphicSubgrid() {
    return verifyClosedPartitionConservationAndDeterminism() &&
           verifyStratigraphicWindowInvarianceAndMultiLevelCoverage();
}

} // namespace derivean::engine::test
