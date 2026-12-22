#include "surface-flow-patch/fn/InjectSeismicFlowCoupling.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow-patch/fn/ApplySurfaceFlowEdgeImpulse.hpp"
#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"
#include "surface-flow-patch/fn/TransferSurfaceFlowCellMassAndEnthalpy.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

bool injectCoseismicTsunamiAcrossSurfaceFlowPatches(std::span<LocalSurfaceFlowPatch*> patches,
                                                    const seismicMechanics::SeismicWaveEvent& waveEvent,
                                                    double* netVolumeChangeCubicMetersOut,
                                                    double* netMassChangeKilogramsOut,
                                                    double* netEnthalpyChangeJoulesOut) noexcept {
    writeOptionalFluidConservationOutputs(0.0, 0.0, 0.0, netVolumeChangeCubicMetersOut, netMassChangeKilogramsOut,
                                          netEnthalpyChangeJoulesOut);
    if (!(waveEvent.coseismicVerticalOffsetMeters > 0.01)) {
        return false;
    }
    const std::vector<LocalSurfaceFlowPatch*> activePatches = collectUniqueActiveSurfaceFlowPatches(patches);
    if (activePatches.empty()) {
        return false;
    }

    const glm::dvec3 epicenterUnit = glm::normalize(waveEvent.epicenterDirectionUnit);
    const glm::dvec3 projectedStrike =
        waveEvent.strikeAxisUnit - glm::dot(waveEvent.strikeAxisUnit, epicenterUnit) * epicenterUnit;
    const glm::dvec3 referenceAxis =
        std::abs(epicenterUnit.y) < 0.9 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
    const glm::dvec3 strikeUnit = glm::length(projectedStrike) > 1.0e-6
                                      ? glm::normalize(projectedStrike)
                                      : glm::normalize(glm::cross(referenceAxis, epicenterUnit));
    const glm::dvec3 crossFaultUnit = glm::normalize(glm::cross(epicenterUnit, strikeUnit));
    const double characteristicCrossWidthMeters = std::clamp(0.02 * waveEvent.hypocenterDepthMeters, 12.0, 250.0);
    const double faultHalfLengthMeters = std::clamp(0.5 * waveEvent.faultLengthMeters, 24.0, 25'000.0);
    const double offsetAmplitudeMeters = std::clamp(waveEvent.coseismicVerticalOffsetMeters, 0.05, 3.0);

    struct ParticipatingCell {
        std::size_t patchIndex = 0U;
        std::size_t cellIndex = 0U;
        double weight = 0.0;
        double dropDepthMeters = 0.0;
    };

    std::vector<ParticipatingCell> participatingCells;
    world::CompensatedSum positiveWeightAreaSum{};
    world::CompensatedSum subtractedVolumeSum{};
    world::CompensatedSum subtractedMassSum{};
    world::CompensatedSum subtractedEnthalpySum{};

    for (std::size_t patchIndex = 0U; patchIndex < activePatches.size(); ++patchIndex) {
        LocalSurfaceFlowPatch& patch = *activePatches[patchIndex];
        const double patchHalfSpanMeters = 0.5 * static_cast<double>(patch.gridSideCells) * patch.cellSpacingMeters;
        const double patchCenterDistance =
            patch.planetRadiusMeters *
            std::acos(std::clamp(glm::dot(patch.centerDirectionUnit, epicenterUnit), -1.0, 1.0));
        const double faultReachMeters =
            std::max(faultHalfLengthMeters * 3.0, characteristicCrossWidthMeters * 6.0) + 1.5 * patchHalfSpanMeters;
        if (patchCenterDistance > faultReachMeters) {
            continue;
        }
        const std::size_t cellCount = patch.state.cells.size();
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const auto& cell = patch.state.cells[cellIndex];
            if (!(cell.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters)) {
                continue;
            }
            const glm::dvec3 deltaFromEpicenter = patch.cellDirectionsUnit[cellIndex] - epicenterUnit;
            const double crossMeters = glm::dot(deltaFromEpicenter, crossFaultUnit) * patch.planetRadiusMeters;
            const double alongMeters = glm::dot(deltaFromEpicenter, strikeUnit) * patch.planetRadiusMeters;
            const double normalizedCross = crossMeters / characteristicCrossWidthMeters;
            const double normalizedAlong = alongMeters / faultHalfLengthMeters;
            if (std::abs(normalizedCross) > 6.0 || std::abs(normalizedAlong) > 4.0) {
                continue;
            }
            const double dipole = std::tanh(normalizedCross) * std::exp(-0.22 * normalizedCross * normalizedCross -
                                                                        0.5 * normalizedAlong * normalizedAlong);
            if (!(std::abs(dipole) > 1.0e-7)) {
                continue;
            }
            const double area = patch.sharedGraph->cellAreasSquareMeters[cellIndex];
            if (dipole < 0.0) {
                const double maximumSafeDrop =
                    std::max(0.0, cell.mobileDepthMeters - std::max(0.20 * cell.mobileDepthMeters, 0.05));
                const double dropDepth = std::min(offsetAmplitudeMeters * (-dipole), maximumSafeDrop);
                if (dropDepth > 0.0) {
                    const double removedVolume = dropDepth * area;
                    const double density = std::max(cell.densityKilogramsPerCubicMeter, 500.0);
                    const double removedMass = removedVolume * density;
                    const double removedEnthalpy =
                        removedMass * computeCellSpecificInternalEnergyInline(cell, cell.temperatureKelvin);
                    world::accumulate(subtractedVolumeSum, removedVolume);
                    world::accumulate(subtractedMassSum, removedMass);
                    world::accumulate(subtractedEnthalpySum, removedEnthalpy);
                    participatingCells.push_back({patchIndex, cellIndex, dipole, dropDepth});
                }
            } else {
                world::accumulate(positiveWeightAreaSum, dipole * area);
                participatingCells.push_back({patchIndex, cellIndex, dipole, 0.0});
            }
        }
    }

    const double totalSubtractedVolume = world::combined(subtractedVolumeSum);
    const double totalSubtractedMass = world::combined(subtractedMassSum);
    const double totalSubtractedEnthalpy = world::combined(subtractedEnthalpySum);
    const double totalPositiveArea = world::combined(positiveWeightAreaSum);
    if (!(totalSubtractedVolume > 0.0) || !(totalSubtractedMass > 0.0) || !(totalPositiveArea > 0.0)) {
        return false;
    }

    std::vector<bool> patchModified(activePatches.size(), false);
    world::CompensatedSum netVolumeCheck{};
    world::CompensatedSum netMassCheck{};
    world::CompensatedSum netEnthalpyCheck{};
    for (const auto& entry : participatingCells) {
        LocalSurfaceFlowPatch& patch = *activePatches[entry.patchIndex];
        auto& cell = patch.state.cells[entry.cellIndex];
        const double area = patch.sharedGraph->cellAreasSquareMeters[entry.cellIndex];
        const double preVolume = cell.mobileDepthMeters * area;
        const double preMass = computeSurfaceFlowCellMassKilograms(patch, entry.cellIndex);
        const double preEnthalpy = computeSurfaceFlowCellEnthalpyJoules(patch, entry.cellIndex);
        if (entry.dropDepthMeters > 0.0) {
            cell.mobileDepthMeters -= entry.dropDepthMeters;
        } else if (entry.weight > 0.0) {
            const double share = (entry.weight * area) / totalPositiveArea;
            depositConservedFluidMassAndEnthalpyIntoCell(patch, entry.cellIndex, totalSubtractedVolume * share,
                                                         totalSubtractedMass * share, totalSubtractedEnthalpy * share);
        }
        const double postVolume = cell.mobileDepthMeters * area;
        const double postMass = computeSurfaceFlowCellMassKilograms(patch, entry.cellIndex);
        const double postEnthalpy = computeSurfaceFlowCellEnthalpyJoules(patch, entry.cellIndex);
        world::accumulate(netVolumeCheck, postVolume - preVolume);
        world::accumulate(netMassCheck, postMass - preMass);
        world::accumulate(netEnthalpyCheck, postEnthalpy - preEnthalpy);
        patchModified[entry.patchIndex] = true;
    }

    for (std::size_t patchIndex = 0U; patchIndex < activePatches.size(); ++patchIndex) {
        if (!patchModified[patchIndex]) {
            continue;
        }
        LocalSurfaceFlowPatch& patch = *activePatches[patchIndex];
        const double gravity = std::max(patch.surfaceGravityMetersPerSecondSquared, 0.5);
        const double velocityKick = std::clamp(0.45 * std::sqrt(gravity * offsetAmplitudeMeters), 0.3, 6.0);
        applyWetSurfaceFlowEdgeMomentumImpulse(patch, [&](std::size_t, std::size_t, const glm::dvec3& firstDirection,
                                                          const glm::dvec3& secondDirection, const glm::dvec3& edgeUnit,
                                                          double meanDepthMeters) noexcept {
            const glm::dvec3 midpoint = glm::normalize(0.5 * (firstDirection + secondDirection));
            const glm::dvec3 deltaFromEpicenter = midpoint - epicenterUnit;
            const double normalizedCross = (glm::dot(deltaFromEpicenter, crossFaultUnit) * patch.planetRadiusMeters) /
                                           characteristicCrossWidthMeters;
            const double normalizedAlong =
                (glm::dot(deltaFromEpicenter, strikeUnit) * patch.planetRadiusMeters) / faultHalfLengthMeters;
            const double envelope =
                std::exp(-0.22 * normalizedCross * normalizedCross - 0.5 * normalizedAlong * normalizedAlong);
            return meanDepthMeters * velocityKick * envelope * glm::dot(crossFaultUnit, edgeUnit);
        });
        patch.hasExternalPhysicalInput = true;
        markCommittedTileStateDigest(patch);
    }

    writeOptionalFluidConservationOutputs(world::combined(netVolumeCheck), world::combined(netMassCheck),
                                          world::combined(netEnthalpyCheck), netVolumeChangeCubicMetersOut,
                                          netMassChangeKilogramsOut, netEnthalpyChangeJoulesOut);
    return true;
}

bool injectCoseismicTsunamiOffsetIntoSurfaceFlowPatch(LocalSurfaceFlowPatch& patch,
                                                      const seismicMechanics::SeismicWaveEvent& waveEvent,
                                                      double* netVolumeChangeCubicMetersOut) noexcept {
    LocalSurfaceFlowPatch* singlePatch = &patch;
    return injectCoseismicTsunamiAcrossSurfaceFlowPatches(std::span{&singlePatch, 1U}, waveEvent,
                                                          netVolumeChangeCubicMetersOut);
}

} // namespace derivean::engine::surfaceFlowPatch
