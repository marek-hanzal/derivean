#pragma once

#include "matter/fn/MaterialTotals.hpp"
#include "seismic-mechanics/fn/EvaluateCrustalElasticProperties.hpp"
#include "seismic-mechanics/schema/LiveSeismicLedger.hpp"
#include "seismic-mechanics/schema/SeismicWaveEvent.hpp"
#include "surface-bolides/fn/DepositedBolideVoxelGrid.hpp"
#include "surface-flow-patch/fn/ApplySurfaceFlowEdgeImpulse.hpp"
#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

// Injects a strictly volume-conserving Okada (1985)-style coseismic dipole vertical seabed displacement
// (sum(A_i * dh_i) == 0) plus barotropic discharge impulse across adjacent wet fluid cells to excite a real tsunami.
[[nodiscard]] inline bool injectCoseismicTsunamiOffsetIntoSurfaceFlowPatch(
    LocalSurfaceFlowPatch& patch, const seismicMechanics::SeismicWaveEvent& waveEvent,
    double* netVolumeChangeCubicMetersOut = nullptr) noexcept {
    if (netVolumeChangeCubicMetersOut != nullptr) {
        *netVolumeChangeCubicMetersOut = 0.0;
    }
    if (!patch.hasActiveMobileFlow || !patch.sharedGraph ||
        patch.state.cells.size() != patch.cellDirectionsUnit.size() ||
        patch.sharedGraph->cellAreasSquareMeters.size() != patch.state.cells.size() ||
        !(waveEvent.coseismicVerticalOffsetMeters > 0.01)) {
        return false;
    }

    const glm::dvec3 epicenterUnit = glm::normalize(waveEvent.epicenterDirectionUnit);
    const glm::dvec3 strikeUnit = glm::normalize(waveEvent.strikeAxisUnit);
    const glm::dvec3 crossFaultUnit = glm::normalize(glm::cross(epicenterUnit, strikeUnit));
    const double halfExtentMeters = 0.5 * static_cast<double>(patch.gridSideCells) * patch.cellSpacingMeters;
    const double centerDistance =
        patch.planetRadiusMeters * std::acos(std::clamp(glm::dot(patch.centerDirectionUnit, epicenterUnit), -1.0, 1.0));
    const double faultInfluenceRadiusMeters = std::max(0.75 * waveEvent.faultLengthMeters, 2.0 * halfExtentMeters);
    if (centerDistance > faultInfluenceRadiusMeters + 1.5 * halfExtentMeters) {
        return false;
    }

    const std::size_t cellCount = patch.state.cells.size();
    std::vector<double> rawWeights(cellCount, 0.0);
    world::CompensatedSum positiveWeightAreaSum{};
    world::CompensatedSum negativeWeightAreaSum{};
    const double characteristicWidth = std::max(0.35 * halfExtentMeters, 24.0);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& cell = patch.state.cells[cellIndex];
        if (!(cell.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters)) {
            continue;
        }
        const glm::dvec3 deltaDirection = patch.cellDirectionsUnit[cellIndex] - patch.centerDirectionUnit;
        const double crossCoordinateMeters = glm::dot(deltaDirection, crossFaultUnit) * patch.planetRadiusMeters;
        const double normalized = crossCoordinateMeters / characteristicWidth;
        const double dipole = std::tanh(normalized) * std::exp(-0.22 * normalized * normalized);
        rawWeights[cellIndex] = dipole;
        const double area = patch.sharedGraph->cellAreasSquareMeters[cellIndex];
        if (dipole > 0.0) {
            world::accumulate(positiveWeightAreaSum, dipole * area);
        } else if (dipole < 0.0) {
            world::accumulate(negativeWeightAreaSum, (-dipole) * area);
        }
    }

    const double positiveArea = world::combined(positiveWeightAreaSum);
    const double negativeArea = world::combined(negativeWeightAreaSum);
    if (!(positiveArea > 0.0) || !(negativeArea > 0.0)) {
        return false;
    }

    const double offsetAmplitudeMeters = std::clamp(waveEvent.coseismicVerticalOffsetMeters, 0.05, 3.0);
    const double negativeScale = offsetAmplitudeMeters;
    world::CompensatedSum subtractedVolumeSum{};
    std::vector<double> cellDeltas(cellCount, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (rawWeights[cellIndex] < 0.0) {
            const auto& cell = patch.state.cells[cellIndex];
            const double maximumSafeDrop =
                std::max(0.0, cell.mobileDepthMeters - std::max(0.20 * cell.mobileDepthMeters, 0.05));
            const double drop = std::min(negativeScale * (-rawWeights[cellIndex]), maximumSafeDrop);
            cellDeltas[cellIndex] = -drop;
            world::accumulate(subtractedVolumeSum, drop * patch.sharedGraph->cellAreasSquareMeters[cellIndex]);
        }
    }

    const double subtractedVolume = world::combined(subtractedVolumeSum);
    if (!(subtractedVolume > 0.0)) {
        return false;
    }
    const double positiveScale = subtractedVolume / positiveArea;
    world::CompensatedSum netVolumeCheck{};
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (rawWeights[cellIndex] > 0.0) {
            cellDeltas[cellIndex] = positiveScale * rawWeights[cellIndex];
        }
        if (cellDeltas[cellIndex] != 0.0) {
            patch.state.cells[cellIndex].mobileDepthMeters += cellDeltas[cellIndex];
            world::accumulate(netVolumeCheck,
                              cellDeltas[cellIndex] * patch.sharedGraph->cellAreasSquareMeters[cellIndex]);
        }
    }

    const double gravity = std::max(patch.surfaceGravityMetersPerSecondSquared, 0.5);
    const double velocityKick = std::clamp(0.45 * std::sqrt(gravity * offsetAmplitudeMeters), 0.3, 6.0);
    applyWetSurfaceFlowEdgeMomentumImpulse(patch, [&](std::size_t, std::size_t, const glm::dvec3&, const glm::dvec3&,
                                                      const glm::dvec3& edgeUnit, double meanDepthMeters) noexcept {
        return meanDepthMeters * velocityKick * glm::dot(crossFaultUnit, edgeUnit);
    });

    if (netVolumeChangeCubicMetersOut != nullptr) {
        *netVolumeChangeCubicMetersOut = world::combined(netVolumeCheck);
    }
    patch.hasExternalPhysicalInput = true;
    markCommittedTileStateDigest(patch);
    return true;
}

// Material-first coupling of pressurized emergent melt from a newly opened seismic fissure into an active
// LocalSurfaceFlowPatch. Strictly returns false with 0.000000 change on cold dry rock.
[[nodiscard]] inline bool injectEmergentFissureMeltIntoSurfaceFlowPatch(
    LocalSurfaceFlowPatch& patch, const seismicMechanics::PersistentSeismicFissureEdit& fissure,
    const seismicMechanics::AuthoritativeMeltAvailabilitySample& meltAvailability) noexcept {
    if (!fissure.hasEmergentMelt || !meltAvailability.hasAuthoritativeShallowMelt ||
        !(meltAvailability.meltTemperatureKelvin >= meltAvailability.solidusTemperatureKelvin) ||
        !patch.hasActiveMobileFlow || patch.state.cells.size() != patch.cellDirectionsUnit.size()) {
        return false;
    }

    bool anyCellModified = false;
    const std::size_t cellCount = patch.state.cells.size();
    const double extrudedDepthMeters = std::clamp(fissure.emergentMeltFillDepthMeters, 0.25, 1.25);
    const double meltTemperatureKelvin = meltAvailability.meltTemperatureKelvin;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        glm::dvec2 localTangentMeters{0.0, 0.0};
        if (!surfaceBolides::projectDirectionToPatchChartMeters(
                fissure.strikeAxisUnit, fissure.centerDirectionUnit, fissure.crossAxisUnit,
                patch.cellDirectionsUnit[cellIndex], fissure.planetRadiusMeters, localTangentMeters)) {
            continue;
        }
        const double normalizedAlong = std::abs(localTangentMeters.x) / std::max(fissure.halfLengthMeters, 1.0);
        const double crossThreshold = std::max(fissure.maximumHalfWidthMeters, 0.65 * patch.cellSpacingMeters);
        if (normalizedAlong >= 1.0 || std::abs(localTangentMeters.y) > crossThreshold) {
            continue;
        }
        auto& cell = patch.state.cells[cellIndex];
        const double tipWeight = std::sqrt(std::max(0.0, 1.0 - normalizedAlong * normalizedAlong));
        const double addedDepth = extrudedDepthMeters * tipWeight;
        const double previousDepth = std::max(cell.mobileDepthMeters, 0.0);
        cell.mobileDepthMeters = previousDepth + addedDepth;
        cell.temperatureKelvin = (previousDepth * cell.temperatureKelvin + addedDepth * meltTemperatureKelvin) /
                                 std::max(cell.mobileDepthMeters, 1.0e-6);
        cell.solidusTemperatureKelvin = meltAvailability.solidusTemperatureKelvin;
        cell.liquidusTemperatureKelvin =
            std::max(meltAvailability.liquidusTemperatureKelvin, meltAvailability.solidusTemperatureKelvin + 50.0);
        cell.liquidMassFraction = std::clamp((cell.temperatureKelvin - cell.solidusTemperatureKelvin) /
                                                 (cell.liquidusTemperatureKelvin - cell.solidusTemperatureKelvin),
                                             0.0, 1.0);
        if (cellIndex < patch.cellSkinTemperaturesKelvin.size()) {
            patch.cellSkinTemperaturesKelvin[cellIndex] =
                std::max(patch.cellSkinTemperaturesKelvin[cellIndex], cell.temperatureKelvin);
        }
        anyCellModified = true;
    }

    if (anyCellModified) {
        patch.hasExternalPhysicalInput = true;
        markCommittedTileStateDigest(patch);
    }
    return anyCellModified;
}

} // namespace derivean::engine::surfaceFlowPatch
