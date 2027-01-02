#include "column-impacts/fn/ColumnImpactExcavationInternal.hpp"

#include "crustal-impacts/fn/AccumulateImpactCraterSample.hpp"
#include "crustal-impacts/fn/CollectImpactFootprintCells.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::columnImpacts::detail {

BasinQuadratureSummary sampleResolvedBasinFootprintQuadrature(const planetColumns::PlanetColumns& columns,
                                                              std::uint32_t hostCell,
                                                              const crustalImpacts::ImpactCraterRecord& freshCrater,
                                                              double surfaceGravityMetersPerSecondSquared,
                                                              double characteristicCellSpacingMeters,
                                                              ColumnImpactApplicationWorkspace& workspace) {
    const auto& grid = *columns.grid;
    const double planetRadiusMeters = columns.parameters.referenceRadiusMeters;
    const auto preparedGeometry =
        crustalImpacts::prepareObliqueCraterGeometry(freshCrater, surfaceGravityMetersPerSecondSquared);
    const double searchRadiusMeters =
        preparedGeometry.outerBoundingRadiusMeters + 1.5 * characteristicCellSpacingMeters;
    auto& footprintCells = workspace.footprintScratch.footprintCells;
    crustalImpacts::collectImpactFootprintCells(grid, preparedGeometry.centerDirection, hostCell, searchRadiusMeters,
                                                planetRadiusMeters, workspace.footprintScratch, footprintCells);

    workspace.quadratureCells.clear();
    workspace.quadratureCellAreasSquareMeters.clear();
    workspace.quadratureElevationDeltasMeters.clear();
    workspace.accretionCells.clear();
    workspace.accretionWeights.clear();
    workspace.meltCells.clear();
    workspace.meltWeights.clear();

    BasinQuadratureSummary summary{};
    const double rimRadiusMeters = std::max(preparedGeometry.rimRadiusMeters, 1.0);
    const double accretionCutoffMeters = 1.5 * rimRadiusMeters;
    const double maximumDepositAngleRadians =
        planetRadiusMeters > 0.0 ? (accretionCutoffMeters / planetRadiusMeters) : std::numbers::pi;
    const double maximumDepositCosine =
        (maximumDepositAngleRadians < std::numbers::pi) ? std::cos(maximumDepositAngleRadians) : -1.0;

    for (const std::uint32_t cellIndex : footprintCells) {
        const auto& cellCenter = grid.cellDirections[cellIndex];
        const double cellArea = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
        const std::uint8_t cornerCount = std::min<std::uint8_t>(grid.cellPolygonVertexCounts[cellIndex], 6U);
        double weightSum = 0.0;
        double elevationSum = 0.0;

        const auto samplePoint = [&](const core::Vector3Double& sampleDirection, double weight) noexcept {
            const auto profile = crustalImpacts::evaluatePreparedObliqueCraterAtDirection(
                freshCrater, preparedGeometry, sampleDirection, planetRadiusMeters, nullptr,
                surfaceGravityMetersPerSecondSquared, false);
            weightSum += weight;
            elevationSum += weight * profile.elevationDeltaMeters;
        };

        // Symmetric 3-point degree-2 Dunavant/Hammer-Stroud triangle quadrature on each Voronoi fan sector
        // (barycentric weights (2/3, 1/6, 1/6) permuted with equal area weights fanArea/3): exact for all linear and
        // quadratic fields with 0% center bias (eliminating the prior +28% center-weighted sampling distortion).
        if (cornerCount >= 3U && cellIndex < grid.cellPolygonCornerDirections.size()) {
            const auto& corners = grid.cellPolygonCornerDirections[cellIndex];
            constexpr double majorBarycentricWeight = 2.0 / 3.0;
            constexpr double minorBarycentricWeight = 1.0 / 6.0;
            for (std::uint8_t slot = 0U; slot < cornerCount; ++slot) {
                const auto& firstCorner = corners[slot];
                const auto& secondCorner = corners[(slot + 1U) % cornerCount];
                const core::Vector3Double firstEdge = core::subtractVectors(firstCorner, cellCenter);
                const core::Vector3Double secondEdge = core::subtractVectors(secondCorner, cellCenter);
                const double fanArea =
                    0.5 * core::computeVectorLength(core::computeCrossProduct(firstEdge, secondEdge));
                if (!(fanArea > 0.0)) {
                    continue;
                }
                const double sampleWeight = fanArea / 3.0;
                const core::Vector3Double centerSample = core::normalizeVector(
                    core::addVectors(core::scaleVector(cellCenter, majorBarycentricWeight),
                                     core::addVectors(core::scaleVector(firstCorner, minorBarycentricWeight),
                                                      core::scaleVector(secondCorner, minorBarycentricWeight))));
                const core::Vector3Double firstCornerSample = core::normalizeVector(
                    core::addVectors(core::scaleVector(cellCenter, minorBarycentricWeight),
                                     core::addVectors(core::scaleVector(firstCorner, majorBarycentricWeight),
                                                      core::scaleVector(secondCorner, minorBarycentricWeight))));
                const core::Vector3Double secondCornerSample = core::normalizeVector(
                    core::addVectors(core::scaleVector(cellCenter, minorBarycentricWeight),
                                     core::addVectors(core::scaleVector(firstCorner, minorBarycentricWeight),
                                                      core::scaleVector(secondCorner, majorBarycentricWeight))));
                samplePoint(centerSample, sampleWeight);
                samplePoint(firstCornerSample, sampleWeight);
                samplePoint(secondCornerSample, sampleWeight);
            }
        }
        if (!(weightSum > 0.0)) {
            samplePoint(cellCenter, 1.0);
        }

        const double meanDeltaMeters = elevationSum / weightSum;
        if (meanDeltaMeters != 0.0) {
            workspace.quadratureCells.push_back(cellIndex);
            workspace.quadratureCellAreasSquareMeters.push_back(cellArea);
            workspace.quadratureElevationDeltasMeters.push_back(meanDeltaMeters);
            if (meanDeltaMeters < 0.0) {
                summary.negativeVolumeCubicMeters += (-meanDeltaMeters) * cellArea;
            } else {
                summary.positiveVolumeCubicMeters += meanDeltaMeters * cellArea;
            }
        }

        const double dotCenter =
            std::clamp(core::computeDotProduct(cellCenter, preparedGeometry.centerDirection), -1.0, 1.0);
        if (dotCenter < maximumDepositCosine) {
            continue;
        }
        const double geodesicDistanceMeters = planetRadiusMeters * std::acos(dotCenter);
        if (geodesicDistanceMeters <= accretionCutoffMeters) {
            const double normalized = geodesicDistanceMeters / accretionCutoffMeters;
            const double weight = cellArea * std::max(1.0 - normalized * normalized, 0.05);
            workspace.accretionCells.push_back(cellIndex);
            workspace.accretionWeights.push_back(weight);
            summary.accretionWeightSum += weight;
        }
        if (geodesicDistanceMeters <= rimRadiusMeters) {
            const double normalized = geodesicDistanceMeters / rimRadiusMeters;
            const double inner = std::max(1.0 - normalized * normalized, 0.05);
            const double weight = cellArea * inner * inner;
            workspace.meltCells.push_back(cellIndex);
            workspace.meltWeights.push_back(weight);
            summary.meltWeightSum += weight;
        }
    }
    return summary;
}

} // namespace derivean::simulation::columnImpacts::detail
