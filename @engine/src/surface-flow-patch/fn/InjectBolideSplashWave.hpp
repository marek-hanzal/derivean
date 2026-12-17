#pragma once

#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"
#include "surface-flow-patch/fn/AbsorbLandedBolideEjecta.hpp"
#include "surface-flow-patch/fn/ApplySurfaceFlowEdgeImpulse.hpp"
#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <numbers>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

// Injects a strictly volume-conserving Ward & Asphaug (2000) radial cavity/rim displacement (sum(A_i * dh_i) == 0),
// outward radial momentum impulse on interior graph edges, and shock thermal energy into mobile fluid cells when a
// live bolide impacts a liquid ocean or lava lake.
[[nodiscard]] inline bool injectBolideSplashWaveIntoSurfaceFlowPatch(
    LocalSurfaceFlowPatch& patch, const surfaceBolides::LiveBolideImpactEventRecord& impactEvent,
    double* netVolumeChangeCubicMetersOut = nullptr) noexcept {
    if (netVolumeChangeCubicMetersOut != nullptr) {
        *netVolumeChangeCubicMetersOut = 0.0;
    }
    if (!patch.hasActiveMobileFlow || !patch.sharedGraph ||
        patch.state.cells.size() != patch.cellDirectionsUnit.size() ||
        patch.sharedGraph->cellAreasSquareMeters.size() != patch.state.cells.size() ||
        !(patch.planetRadiusMeters > 0.0)) {
        return false;
    }

    const glm::dvec3 impactDirection = glm::normalize(glm::dvec3{impactEvent.forecast.impactDirectionUnit.coordinateX,
                                                                 impactEvent.forecast.impactDirectionUnit.coordinateY,
                                                                 impactEvent.forecast.impactDirectionUnit.coordinateZ});
    const double patchSpanMeters = static_cast<double>(patch.gridSideCells) * patch.cellSpacingMeters;
    const double centerSeparationMeters =
        patch.planetRadiusMeters *
        std::acos(std::clamp(glm::dot(patch.centerDirectionUnit, impactDirection), -1.0, 1.0));
    const double rawRimRadius = std::max(static_cast<double>(impactEvent.forecast.predictedCrater.rimRadiusMeters),
                                         4.5 * std::max(impactEvent.forecast.projectileDiameterMeters, 1.5));
    const double cavityRadiusMeters = std::clamp(0.85 * rawRimRadius, 6.0, 0.28 * patchSpanMeters);
    const double outerRimRadiusMeters = std::min(1.90 * cavityRadiusMeters, 0.48 * patchSpanMeters);
    if (centerSeparationMeters > 0.75 * patchSpanMeters + outerRimRadiusMeters) {
        return false;
    }

    const std::size_t cellCount = patch.state.cells.size();
    std::vector<double> cellRadiiMeters(cellCount, 1.0e9);
    double centerFluidDepthMeters = 0.0;
    double closestWetDistanceMeters = 1.0e9;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& cell = patch.state.cells[cellIndex];
        if (!(cell.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters)) {
            continue;
        }
        const double dotProduct = std::clamp(glm::dot(patch.cellDirectionsUnit[cellIndex], impactDirection), -1.0, 1.0);
        const double radialDistance = patch.planetRadiusMeters * std::acos(dotProduct);
        cellRadiiMeters[cellIndex] = radialDistance;
        if (radialDistance < closestWetDistanceMeters) {
            closestWetDistanceMeters = radialDistance;
            centerFluidDepthMeters = cell.mobileDepthMeters;
        }
    }
    if (!(centerFluidDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters) ||
        closestWetDistanceMeters > outerRimRadiusMeters) {
        return false;
    }

    const double maximumCavityDepthMeters =
        std::clamp(std::min(0.32 * cavityRadiusMeters, 0.65 * centerFluidDepthMeters), 0.25, 10.0);

    // 1. Compute inner cavity excavation and outer rim positive weights for exact discrete volume conservation.
    world::CompensatedSum excavatedVolumeSum{};
    world::CompensatedSum rimWeightAreaSum{};
    std::vector<double> depthDeltas(cellCount, 0.0);
    std::vector<double> rimWeights(cellCount, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double radius = cellRadiiMeters[cellIndex];
        if (radius >= outerRimRadiusMeters) {
            continue;
        }
        const auto& cell = patch.state.cells[cellIndex];
        const double cellArea = patch.sharedGraph->cellAreasSquareMeters[cellIndex];
        if (radius < cavityRadiusMeters) {
            const double normalized = radius / cavityRadiusMeters;
            const double desiredDepression = maximumCavityDepthMeters * (1.0 - normalized * normalized);
            const double maximumSafeDrop =
                std::max(0.0, cell.mobileDepthMeters - std::max(0.15 * cell.mobileDepthMeters, 0.05));
            const double actualDrop = std::min(desiredDepression, maximumSafeDrop);
            if (actualDrop > 0.0) {
                depthDeltas[cellIndex] = -actualDrop;
                world::accumulate(excavatedVolumeSum, actualDrop * cellArea);
            }
        } else {
            const double ringFraction =
                (radius - cavityRadiusMeters) / std::max(outerRimRadiusMeters - cavityRadiusMeters, 1.0e-3);
            const double sineValue = std::sin(std::numbers::pi * std::clamp(ringFraction, 0.0, 1.0));
            const double weight = sineValue * sineValue;
            rimWeights[cellIndex] = weight;
            world::accumulate(rimWeightAreaSum, weight * cellArea);
        }
    }

    const double excavatedVolumeCubicMeters = world::combined(excavatedVolumeSum);
    const double rimWeightedArea = world::combined(rimWeightAreaSum);
    if (!(excavatedVolumeCubicMeters > 0.0) || !(rimWeightedArea > 0.0)) {
        return false;
    }

    const double rimAmplitudeMeters = excavatedVolumeCubicMeters / rimWeightedArea;
    world::CompensatedSum netVolumeCheck{};
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (rimWeights[cellIndex] > 0.0) {
            depthDeltas[cellIndex] = rimAmplitudeMeters * rimWeights[cellIndex];
        }
        const double deltaHeight = depthDeltas[cellIndex];
        if (deltaHeight != 0.0) {
            patch.state.cells[cellIndex].mobileDepthMeters += deltaHeight;
            world::accumulate(netVolumeCheck, deltaHeight * patch.sharedGraph->cellAreasSquareMeters[cellIndex]);
        }
        const double radius = cellRadiiMeters[cellIndex];
        auto& cell = patch.state.cells[cellIndex];
        if (radius < 1.25 * cavityRadiusMeters) {
            const double thermalWeight =
                1.0 - simulation::crustalImpacts::evaluateCubicSmoothstep(0.35, 1.25, radius / cavityRadiusMeters);
            const double heatedTemperature =
                cell.temperatureKelvin +
                thermalWeight * std::max(0.0, impactEvent.peakShockTemperatureKelvin - cell.temperatureKelvin);
            if (heatedTemperature > cell.temperatureKelvin) {
                cell.temperatureKelvin = heatedTemperature;
                if (cell.liquidusTemperatureKelvin > cell.solidusTemperatureKelvin) {
                    cell.liquidMassFraction =
                        std::clamp((cell.temperatureKelvin - cell.solidusTemperatureKelvin) /
                                       (cell.liquidusTemperatureKelvin - cell.solidusTemperatureKelvin),
                                   0.0, 1.0);
                }
            }
            if (cellIndex < patch.cellSkinTemperaturesKelvin.size()) {
                patch.cellSkinTemperaturesKelvin[cellIndex] =
                    std::max(patch.cellSkinTemperaturesKelvin[cellIndex], cell.temperatureKelvin);
            }
        } else if (rimWeights[cellIndex] > 0.05 && cellIndex < patch.cellSkinTemperaturesKelvin.size()) {
            const double overturn = std::clamp(rimWeights[cellIndex] * 1.15, 0.0, 1.0);
            patch.cellSkinTemperaturesKelvin[cellIndex] = std::max(
                patch.cellSkinTemperaturesKelvin[cellIndex],
                patch.cellSkinTemperaturesKelvin[cellIndex] +
                    overturn * std::max(0.0, cell.temperatureKelvin - patch.cellSkinTemperaturesKelvin[cellIndex]));
        }
    }

    const double gravity = std::max(patch.surfaceGravityMetersPerSecondSquared, 0.5);
    const double peakRadialVelocity = std::clamp(0.65 * std::sqrt(gravity * maximumCavityDepthMeters), 1.5, 12.0);
    applyWetSurfaceFlowEdgeMomentumImpulse(
        patch, [&](std::size_t firstCellIndex, std::size_t secondCellIndex, const glm::dvec3& firstDirection,
                   const glm::dvec3& secondDirection, const glm::dvec3& edgeUnit, double meanDepthMeters) noexcept {
            const double edgeRadius = 0.5 * (cellRadiiMeters[firstCellIndex] + cellRadiiMeters[secondCellIndex]);
            if (edgeRadius >= outerRimRadiusMeters || !(edgeRadius > 0.25)) {
                return 0.0;
            }
            const glm::dvec3 midpoint = glm::normalize(0.5 * (firstDirection + secondDirection));
            const glm::dvec3 radialOutward = midpoint - glm::dot(midpoint, impactDirection) * impactDirection;
            const double radialLength = glm::length(radialOutward);
            if (!(radialLength > 1.0e-12)) {
                return 0.0;
            }
            const double projection = glm::dot(radialOutward / radialLength, edgeUnit);
            const double waveProfile =
                std::sin(std::numbers::pi * std::clamp(edgeRadius / outerRimRadiusMeters, 0.0, 1.0));
            return meanDepthMeters * peakRadialVelocity * waveProfile * projection;
        });

    if (netVolumeChangeCubicMetersOut != nullptr) {
        *netVolumeChangeCubicMetersOut = world::combined(netVolumeCheck);
    }
    patch.hasExternalPhysicalInput = true;
    markCommittedTileStateDigest(patch);
    return true;
}

} // namespace derivean::engine::surfaceFlowPatch
