#include "crustal-impacts/fn/BakeImpactCraterOnGrid.hpp"

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/AccumulateImpactCraterSample.hpp"
#include "crustal-impacts/fn/EvaluateImpactCraterProfile.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <vector>

namespace derivean::simulation::crustalImpacts {
namespace {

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

    const PreparedObliqueCraterGeometry preparedGeometry = prepareObliqueCraterGeometry(crater);
    const core::Vector3Double& centerDirection = preparedGeometry.centerDirection;
    const double outerRadiusMeters = preparedGeometry.outerBoundingRadiusMeters;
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
            const CraterProfileEvaluation profile =
                evaluatePreparedObliqueCraterAtDirection(crater, preparedGeometry, sampleDirection, planetRadiusMeters);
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

    double floatVolumeResidualCubicMeters = 0.0;
    std::uint32_t compensationCellIndex = cellCount;
    double compensationCellAreaSquareMeters = 0.0;
    double bestCompensationMagnitudeMeters = std::numeric_limits<double>::max();

    for (const auto& entry : cellResults) {
        const double balancedDeltaMeters =
            hasBothSigns ? (entry.rawElevationDeltaMeters > 0.0 ? (entry.rawElevationDeltaMeters * positiveScale)
                                                                : entry.rawElevationDeltaMeters)
                         : (entry.rawElevationDeltaMeters - residualMeanMeters);
        const float beforeRelief = catalogInOut.cellBakedImpactReliefMeters[entry.cellIndex];
        const float afterRelief = beforeRelief + static_cast<float>(balancedDeltaMeters);
        catalogInOut.cellBakedImpactReliefMeters[entry.cellIndex] = afterRelief;

        const double actualFloatDeltaMeters = static_cast<double>(afterRelief) - static_cast<double>(beforeRelief);
        floatVolumeResidualCubicMeters += actualFloatDeltaMeters * entry.cellAreaSquareMeters;

        const double afterMagnitudeMeters = std::abs(static_cast<double>(afterRelief));
        if (entry.cellAreaSquareMeters > 0.0 && afterMagnitudeMeters > 1.0 &&
            afterMagnitudeMeters < bestCompensationMagnitudeMeters) {
            bestCompensationMagnitudeMeters = afterMagnitudeMeters;
            compensationCellIndex = entry.cellIndex;
            compensationCellAreaSquareMeters = entry.cellAreaSquareMeters;
        }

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

    // Absorb aggregate binary32 storage rounding residual on the lowest-ULP outer footprint cell (> 1 m relief)
    // so even float32 cellBakedImpactReliefMeters conserves baked volume to < 1e-10 relative error.
    if (compensationCellIndex < cellCount && compensationCellAreaSquareMeters > 0.0 &&
        floatVolumeResidualCubicMeters != 0.0) {
        const double correctionMeters = -floatVolumeResidualCubicMeters / compensationCellAreaSquareMeters;
        if (std::abs(correctionMeters) < 0.05 * bestCompensationMagnitudeMeters) {
            catalogInOut.cellBakedImpactReliefMeters[compensationCellIndex] = static_cast<float>(
                static_cast<double>(catalogInOut.cellBakedImpactReliefMeters[compensationCellIndex]) +
                correctionMeters);
        }
    }

    if (surfaceFeedbackOut != nullptr && !transfer.cells.empty()) {
        surfaceFeedbackOut->bakedCraterTransfers.push_back(std::move(transfer));
        surfaceFeedbackOut->hasAnyStratigraphyOrReliefChange = true;
    }
}

} // namespace derivean::simulation::crustalImpacts
