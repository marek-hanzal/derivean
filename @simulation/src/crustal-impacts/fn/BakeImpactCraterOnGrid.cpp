#include "crustal-impacts/fn/BakeImpactCraterOnGrid.hpp"

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/EvaluateImpactCraterProfile.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <vector>

namespace derivean::simulation::crustalImpacts {
namespace {

[[nodiscard]] double computeGeodesicDistanceMeters(const core::Vector3Double& firstUnit,
                                                   const core::Vector3Double& secondUnit,
                                                   double planetRadiusMeters) noexcept {
    const double deltaX = firstUnit.coordinateX - secondUnit.coordinateX;
    const double deltaY = firstUnit.coordinateY - secondUnit.coordinateY;
    const double deltaZ = firstUnit.coordinateZ - secondUnit.coordinateZ;
    const double chordLength = std::sqrt(deltaX * deltaX + deltaY * deltaY + deltaZ * deltaZ);
    return chordLength < 0.05 ? (planetRadiusMeters * chordLength)
                              : (2.0 * planetRadiusMeters * std::asin(std::min(0.5 * chordLength, 1.0)));
}

void collectCraterFootprintCells(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                 const core::Vector3Double& centerDirection, std::uint32_t hostCellIndex,
                                 double searchRadiusMeters, double planetRadiusMeters,
                                 std::vector<std::uint32_t>& cellsOut) {
    cellsOut.clear();
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (cellCount == 0U || hostCellIndex >= cellCount) {
        return;
    }
    const double searchArcRadians = std::min(searchRadiusMeters / std::max(planetRadiusMeters, 1.0), std::numbers::pi);
    const double minimumCosine = std::cos(searchArcRadians);

    std::vector<std::uint8_t> visited(cellCount, 0U);
    visited[hostCellIndex] = 1U;
    cellsOut.push_back(hostCellIndex);
    for (std::size_t cursor = 0U; cursor < cellsOut.size(); ++cursor) {
        const std::uint32_t cellIndex = cellsOut[cursor];
        const std::uint8_t neighborCount = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[cellIndex], 6U);
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighbor = surfaceGrid.cellNeighborIndices[cellIndex][slot];
            if (neighbor >= cellCount || visited[neighbor] != 0U) {
                continue;
            }
            if (core::computeDotProduct(surfaceGrid.cellDirections[neighbor], centerDirection) >= minimumCosine) {
                visited[neighbor] = 1U;
                cellsOut.push_back(neighbor);
            }
        }
    }
    std::ranges::sort(cellsOut);
}

void accumulateBrecciaDamageBoost(std::vector<float>& cellPlasticDamageBoost, std::uint32_t cellIndex,
                                  double boost) noexcept {
    if (cellIndex >= cellPlasticDamageBoost.size() || !(boost > 0.0)) {
        return;
    }
    const double prior = std::clamp(static_cast<double>(cellPlasticDamageBoost[cellIndex]), 0.0, 0.98);
    const double clampedBoost = std::clamp(boost, 0.0, 0.98);
    const double combined = 1.0 - (1.0 - prior) * (1.0 - clampedBoost);
    cellPlasticDamageBoost[cellIndex] = static_cast<float>(std::clamp(combined, 0.0, 0.98));
}

} // namespace

void bakeImpactCraterIntoSurfaceGrid(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                     double planetRadiusMeters, const ImpactCraterRecord& crater,
                                     ImpactCraterCatalog& catalogInOut,
                                     CrustalImpactSurfaceFeedback* surfaceFeedbackOut) {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (cellCount == 0U || !(planetRadiusMeters > 0.0) || !(crater.rimRadiusMeters > 0.0F) ||
        crater.hostCellIndex >= cellCount) {
        return;
    }
    if (catalogInOut.cellBakedImpactReliefMeters.size() != cellCount) {
        catalogInOut.cellBakedImpactReliefMeters.assign(cellCount, 0.0F);
    }

    const core::Vector3Double centerDirection = core::normalizeVector(core::Vector3Double{
        static_cast<double>(crater.centerDirectionX),
        static_cast<double>(crater.centerDirectionY),
        static_cast<double>(crater.centerDirectionZ),
    });
    const double outerMultiple = computeEjectaOuterRadiusMultiple(static_cast<double>(crater.complexityBlend));
    const double outerRadiusMeters = static_cast<double>(crater.rimRadiusMeters) * outerMultiple;
    const double characteristicCellSpacingMeters =
        planetRadiusMeters * std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(cellCount));
    const double searchRadiusMeters = outerRadiusMeters + 1.5 * characteristicCellSpacingMeters;

    std::vector<std::uint32_t> footprintCells;
    collectCraterFootprintCells(surfaceGrid, centerDirection, crater.hostCellIndex, searchRadiusMeters,
                                planetRadiusMeters, footprintCells);
    if (footprintCells.empty()) {
        return;
    }

    struct CellQuadratureResult {
        std::uint32_t cellIndex = 0U;
        double cellAreaSquareMeters = 0.0;
        double rawElevationDeltaMeters = 0.0;
        double brecciaDamageBoost = 0.0;
    };

    const double radiusSquared = planetRadiusMeters * planetRadiusMeters;
    std::vector<CellQuadratureResult> cellResults;
    cellResults.reserve(footprintCells.size());

    double negativeVolume = 0.0;
    double positiveVolume = 0.0;
    double touchedAreaSum = 0.0;

    for (const std::uint32_t cellIndex : footprintCells) {
        const auto& cellCenter = surfaceGrid.cellDirections[cellIndex];
        const std::uint8_t cornerCount = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[cellIndex], 6U);
        double weightSum = 0.0;
        double elevationSum = 0.0;
        double damageSum = 0.0;

        const auto accumulateQuadraturePoint = [&](const core::Vector3Double& sampleDirection, double weight) noexcept {
            const double radialDistanceMeters =
                computeGeodesicDistanceMeters(centerDirection, sampleDirection, planetRadiusMeters);
            const CraterProfileEvaluation profile = evaluateImpactCraterProfile(crater, radialDistanceMeters);
            weightSum += weight;
            elevationSum += weight * profile.elevationDeltaMeters;
            damageSum += weight * profile.brecciaDamageBoost;
        };

        if (cornerCount >= 3U && cellIndex < surfaceGrid.cellPolygonCornerDirections.size()) {
            const auto& corners = surfaceGrid.cellPolygonCornerDirections[cellIndex];
            for (std::uint8_t slot = 0U; slot < cornerCount; ++slot) {
                const auto& cornerFirst = corners[slot];
                const auto& cornerSecond = corners[(slot + 1U) % cornerCount];
                const core::Vector3Double edgeFirst = core::subtractVectors(cornerFirst, cellCenter);
                const core::Vector3Double edgeSecond = core::subtractVectors(cornerSecond, cellCenter);
                const double fanArea =
                    0.5 * core::computeVectorLength(core::computeCrossProduct(edgeFirst, edgeSecond));
                if (!(fanArea > 0.0)) {
                    continue;
                }
                const core::Vector3Double outerCentroid = core::normalizeVector(
                    core::addVectors(core::scaleVector(cellCenter, 1.0 / 3.0),
                                     core::addVectors(core::scaleVector(cornerFirst, 1.0 / 3.0),
                                                      core::scaleVector(cornerSecond, 1.0 / 3.0))));
                const core::Vector3Double innerPoint = core::normalizeVector(core::addVectors(
                    core::scaleVector(cellCenter, 0.60),
                    core::addVectors(core::scaleVector(cornerFirst, 0.20), core::scaleVector(cornerSecond, 0.20))));
                accumulateQuadraturePoint(outerCentroid, 0.65 * fanArea);
                accumulateQuadraturePoint(innerPoint, 0.35 * fanArea);
            }
        }
        if (!(weightSum > 0.0)) {
            accumulateQuadraturePoint(cellCenter, 1.0);
        }

        const double meanElevationDelta = elevationSum / weightSum;
        const double meanDamageBoost = damageSum / weightSum;
        if (meanElevationDelta == 0.0 && meanDamageBoost == 0.0) {
            continue;
        }
        const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        touchedAreaSum += cellArea;
        if (meanElevationDelta < 0.0) {
            negativeVolume += (-meanElevationDelta) * cellArea;
        } else if (meanElevationDelta > 0.0) {
            positiveVolume += meanElevationDelta * cellArea;
        }
        cellResults.push_back(CellQuadratureResult{
            .cellIndex = cellIndex,
            .cellAreaSquareMeters = cellArea,
            .rawElevationDeltaMeters = meanElevationDelta,
            .brecciaDamageBoost = meanDamageBoost,
        });
    }

    if (cellResults.empty()) {
        return;
    }

    // Exact volume-conserving balance: match positive ejecta volume to negative excavated volume (or remove mean
    // residual when single-signed) so sum(cellArea * deltaElevation) == 0 to < 1e-14.
    const bool hasBothSigns = negativeVolume > 0.0 && positiveVolume > 0.0;
    const double positiveScale = hasBothSigns ? (negativeVolume / positiveVolume) : 1.0;
    const double residualMeanMeters =
        (!hasBothSigns && touchedAreaSum > 0.0) ? ((positiveVolume - negativeVolume) / touchedAreaSum) : 0.0;

    BakedCraterStratigraphyTransfer transfer{};
    if (surfaceFeedbackOut != nullptr) {
        transfer.cells.reserve(cellResults.size());
    }

    for (const auto& entry : cellResults) {
        const double balancedDeltaMeters =
            hasBothSigns ? (entry.rawElevationDeltaMeters > 0.0 ? (entry.rawElevationDeltaMeters * positiveScale)
                                                                : entry.rawElevationDeltaMeters)
                         : (entry.rawElevationDeltaMeters - residualMeanMeters);
        catalogInOut.cellBakedImpactReliefMeters[entry.cellIndex] += static_cast<float>(balancedDeltaMeters);

        if (surfaceFeedbackOut != nullptr) {
            transfer.cells.push_back(BakedCraterCellTransfer{
                .cellIndex = entry.cellIndex,
                .targetElevationDeltaMeters = balancedDeltaMeters,
                .excavationThicknessDemandMeters = std::max(0.0, -balancedDeltaMeters),
                .ejectaDepositWeight = std::max(0.0, balancedDeltaMeters) * entry.cellAreaSquareMeters,
            });
            if (entry.brecciaDamageBoost > 0.0) {
                accumulateBrecciaDamageBoost(surfaceFeedbackOut->cellPlasticDamageBoost, entry.cellIndex,
                                             entry.brecciaDamageBoost);
                surfaceFeedbackOut->hasAnyDamageChange = true;
            }
        }
    }

    if (surfaceFeedbackOut != nullptr && !transfer.cells.empty()) {
        surfaceFeedbackOut->bakedCraterTransfers.push_back(std::move(transfer));
        surfaceFeedbackOut->hasAnyStratigraphyOrReliefChange = true;
    }
}

} // namespace derivean::simulation::crustalImpacts
