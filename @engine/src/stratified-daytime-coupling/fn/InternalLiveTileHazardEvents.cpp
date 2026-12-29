#include "stratified-daytime-coupling/fn/InternalLiveTileHazardEvents.hpp"

#include "seismic-mechanics/fn/PropagateSeismicWaves.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::stratifiedDaytimeCoupling::detail {
namespace {

using namespace derivean::engine::stratifiedContinuum;

[[nodiscard]] double distanceToTileLocalRectangleMeters(const StratifiedMatterVolumeTile& tile, double localEastMeters,
                                                        double localNorthMeters) noexcept {
    const double minimumEast = tile.volume.originEastMeters;
    const double maximumEast =
        minimumEast + static_cast<double>(tile.volume.columnCountEast) * tile.volume.columnSpacingMeters;
    const double minimumNorth = tile.volume.originNorthMeters;
    const double maximumNorth =
        minimumNorth + static_cast<double>(tile.volume.columnCountNorth) * tile.volume.columnSpacingMeters;
    const double clampedEast = std::clamp(localEastMeters, minimumEast, maximumEast);
    const double clampedNorth = std::clamp(localNorthMeters, minimumNorth, maximumNorth);
    return std::hypot(localEastMeters - clampedEast, localNorthMeters - clampedNorth);
}

[[nodiscard]] double queryRecordedSeismicPeakAcceleration(const StratifiedDaytimeSessionState& sessionState,
                                                          const TileEventApplicationOverlay* localOverlay,
                                                          const StratifiedEventTileApplicationKey& applicationKey) {
    double recordedPeak = 0.0;
    if (const auto iterator = sessionState.appliedSeismicWavePeakAccelerations.find(applicationKey);
        iterator != sessionState.appliedSeismicWavePeakAccelerations.end()) {
        recordedPeak = std::max(recordedPeak, iterator->second);
    }
    if (localOverlay != nullptr) {
        if (const auto iterator = localOverlay->appliedSeismicWavePeakAccelerations.find(applicationKey);
            iterator != localOverlay->appliedSeismicWavePeakAccelerations.end()) {
            recordedPeak = std::max(recordedPeak, iterator->second);
        }
    }
    return recordedPeak;
}

} // namespace

void recordBolideCratersForQuantum(StratifiedDaytimeSessionState& sessionState,
                                   const surfaceBolides::LiveBolideCraterLedger* craterLedger,
                                   std::uint64_t quantumIndex) {
    if (craterLedger == nullptr) {
        return;
    }
    const std::size_t craterCount = craterLedger->craters.size();
    for (std::size_t craterIndex = 0U; craterIndex < craterCount; ++craterIndex) {
        const auto& edit = craterLedger->craters[craterIndex];
        if (edit.eventIdentifier == 0U || !(edit.crater.rimRadiusMeters > 0.0F) ||
            !(edit.crater.excavationDepthMeters > 0.0F)) {
            continue;
        }
        if (sessionState.recordedBolideCraterIdentifiers.contains(edit.eventIdentifier)) {
            continue;
        }
        const glm::dvec3 rawDirection{static_cast<double>(edit.crater.centerDirectionX),
                                      static_cast<double>(edit.crater.centerDirectionY),
                                      static_cast<double>(edit.crater.centerDirectionZ)};
        const double directionLength = glm::length(rawDirection);
        if (!std::isfinite(directionLength) || directionLength <= 1.0e-12) {
            continue;
        }
        sessionState.recordedBolideCraterIdentifiers.insert(edit.eventIdentifier);
        sessionState.recordedBolideCraters.push_back(RecordedBolideCraterHazardEvent{
            .eventIdentifier = edit.eventIdentifier,
            .firstObservedQuantumIndex = quantumIndex,
            .centerDirectionUnit = rawDirection / directionLength,
            .rimRadiusMeters = static_cast<double>(edit.crater.rimRadiusMeters),
            .excavationDepthMeters = static_cast<double>(edit.crater.excavationDepthMeters),
            .impactThermalHeatingKelvin =
                std::max(0.0, edit.peakShockFloorTemperatureKelvin - edit.ambientFloorTemperatureKelvin),
        });
    }
}

void appendIdempotentRecordedBolideExcavationsForTile(const StratifiedMatterVolumeTile& tile,
                                                      std::uint64_t quantumIndex,
                                                      const StratifiedDaytimeSessionState& sessionState,
                                                      const TileEventApplicationOverlay* localOverlay,
                                                      StratifiedDaytimeStepParameters& parameters,
                                                      PendingTileEventApplications& pendingApplicationsOut) {
    if (sessionState.recordedBolideCraters.empty() || !(tile.planetRadiusMeters > 0.0)) {
        return;
    }
    for (const RecordedBolideCraterHazardEvent& crater : sessionState.recordedBolideCraters) {
        if (crater.firstObservedQuantumIndex > quantumIndex) {
            continue;
        }
        const StratifiedEventTileApplicationKey applicationKey{
            .eventIdentifier = crater.eventIdentifier,
            .tileKey = tile.key,
        };
        if (sessionState.appliedBolideCraterEvents.contains(applicationKey) ||
            (localOverlay != nullptr && localOverlay->appliedBolideCraterEvents.contains(applicationKey))) {
            continue;
        }
        const double alignment = glm::dot(crater.centerDirectionUnit, tile.centerDirectionUnit);
        if (!(alignment > 0.5)) {
            continue;
        }
        const double scaleMeters = tile.planetRadiusMeters / alignment;
        const double localEastMeters = tile.volume.originEastMeters + tile.halfExtentEastMeters +
                                       scaleMeters * glm::dot(crater.centerDirectionUnit, tile.eastAxisUnit);
        const double localNorthMeters = tile.volume.originNorthMeters + tile.halfExtentNorthMeters +
                                        scaleMeters * glm::dot(crater.centerDirectionUnit, tile.northAxisUnit);
        const double outerEffectRadiusMeters = crater.rimRadiusMeters * defaultImpactorEjectaRimOuterRadiusMultiplier;
        if (distanceToTileLocalRectangleMeters(tile, localEastMeters, localNorthMeters) > outerEffectRadiusMeters) {
            continue;
        }
        parameters.impactorExcavations.push_back(ImpactorExcavationSpecification{
            .impactCenterEastMeters = localEastMeters,
            .impactCenterNorthMeters = localNorthMeters,
            .transientCavityRadiusMeters = crater.rimRadiusMeters,
            .transientCavityDepthMeters = crater.excavationDepthMeters,
            .impactThermalHeatingKelvin = crater.impactThermalHeatingKelvin,
        });
        pendingApplicationsOut.bolideCraterKeys.push_back(applicationKey);
    }
}

void appendIdempotentRecordedSeismicForcingForTile(const StratifiedMatterVolumeTile& tile,
                                                   const RecordedDaytimeQuantumEntry& recordedQuantum,
                                                   const StratifiedDaytimeSessionState& sessionState,
                                                   const TileEventApplicationOverlay* localOverlay,
                                                   StratifiedDaytimeStepParameters& parameters,
                                                   PendingTileEventApplications& pendingApplicationsOut) {
    if (recordedQuantum.activeSeismicWaves.empty()) {
        return;
    }
    constexpr double minimumEffectiveGroundAccelerationMetersPerSecondSquared = 0.05;
    constexpr double shearModulusReferencePascals = 3.0e10;
    constexpr double nearFieldAttenuationCutoffMeters = 500.0;
    double accumulatedPeakHorizontal = 0.0;
    double accumulatedPeakVertical = 0.0;
    double accumulatedDynamicShearStressPascals = 0.0;
    double strongestWaveEffectivePeak = 0.0;

    for (const auto& wave : recordedQuantum.activeSeismicWaves) {
        if (wave.eventIdentifier == 0U) {
            continue;
        }
        const auto motion = seismicMechanics::evaluateSingleSeismicWaveMotion(
            wave, recordedQuantum.seismicTimestamp, tile.centerDirectionUnit, tile.eastAxisUnit,
            tile.centerDirectionUnit, -tile.northAxisUnit);
        const double accelerationEast = motion.accelerationChartMetersPerSecondSquared.x;
        const double accelerationNorth = -motion.accelerationChartMetersPerSecondSquared.z;
        const double accelerationUp = motion.accelerationChartMetersPerSecondSquared.y;
        const double horizontalMagnitude = std::hypot(accelerationEast, accelerationNorth);
        const double effectivePeak = std::max(
            {motion.peakGroundAccelerationMetersPerSecondSquared, horizontalMagnitude, std::abs(accelerationUp)});
        if (!std::isfinite(effectivePeak) || effectivePeak < minimumEffectiveGroundAccelerationMetersPerSecondSquared) {
            continue;
        }
        const StratifiedEventTileApplicationKey applicationKey{
            .eventIdentifier = wave.eventIdentifier,
            .tileKey = tile.key,
        };
        const double recordedPeak = queryRecordedSeismicPeakAcceleration(sessionState, localOverlay, applicationKey);
        if (recordedPeak > 0.0 && effectivePeak <= recordedPeak * 1.05) {
            continue;
        }
        parameters.coseismicLoading.enableCoseismicLoading = true;
        parameters.coseismicLoading.groundAccelerationEastMetersPerSecondSquared += accelerationEast;
        parameters.coseismicLoading.groundAccelerationNorthMetersPerSecondSquared += accelerationNorth;
        parameters.coseismicLoading.groundAccelerationUpMetersPerSecondSquared += accelerationUp;
        accumulatedPeakHorizontal += std::max(horizontalMagnitude, motion.peakGroundAccelerationMetersPerSecondSquared);
        accumulatedPeakVertical += std::abs(accelerationUp);
        accumulatedDynamicShearStressPascals += std::max(0.0, motion.dynamicShearStressPascals);
        if (effectivePeak > strongestWaveEffectivePeak && tile.planetRadiusMeters > 0.0) {
            strongestWaveEffectivePeak = effectivePeak;
            const double epicenterLength = glm::length(wave.epicenterDirectionUnit);
            if (epicenterLength > 1.0e-12) {
                const glm::dvec3 epicenterUnit = wave.epicenterDirectionUnit / epicenterLength;
                const double alignment = glm::dot(epicenterUnit, tile.centerDirectionUnit);
                const double epicentralMeters = tile.planetRadiusMeters * std::acos(std::clamp(alignment, -1.0, 1.0));
                const double hypocentralMeters =
                    std::hypot(epicentralMeters, std::max(wave.hypocenterDepthMeters, 0.0));
                if (alignment > 0.5 && hypocentralMeters < nearFieldAttenuationCutoffMeters) {
                    const double scaleMeters = tile.planetRadiusMeters / alignment;
                    parameters.coseismicLoading.epicenterEastMeters =
                        tile.volume.originEastMeters + tile.halfExtentEastMeters +
                        scaleMeters * glm::dot(epicenterUnit, tile.eastAxisUnit);
                    parameters.coseismicLoading.epicenterNorthMeters =
                        tile.volume.originNorthMeters + tile.halfExtentNorthMeters +
                        scaleMeters * glm::dot(epicenterUnit, tile.northAxisUnit);
                    parameters.coseismicLoading.attenuationRadiusMeters =
                        std::max(hypocentralMeters, minimumCoseismicAttenuationRadiusMeters);
                } else {
                    parameters.coseismicLoading.attenuationRadiusMeters = 0.0;
                }
            }
        }
        pendingApplicationsOut.seismicWavePeakAccelerations.emplace_back(applicationKey, effectivePeak);
    }

    if (parameters.coseismicLoading.enableCoseismicLoading) {
        const double vectorHorizontal =
            std::hypot(parameters.coseismicLoading.groundAccelerationEastMetersPerSecondSquared,
                       parameters.coseismicLoading.groundAccelerationNorthMetersPerSecondSquared);
        parameters.coseismicLoading.peakGroundAccelerationHorizontalMetersPerSecondSquared =
            std::max(vectorHorizontal, accumulatedPeakHorizontal);
        parameters.coseismicLoading.peakGroundAccelerationVerticalMetersPerSecondSquared = std::max(
            std::abs(parameters.coseismicLoading.groundAccelerationUpMetersPerSecondSquared), accumulatedPeakVertical);
        parameters.coseismicLoading.dynamicShearStressPascals = accumulatedDynamicShearStressPascals;
        parameters.coseismicLoading.coseismicShearStrain =
            accumulatedDynamicShearStressPascals / shearModulusReferencePascals;
    }
}

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail
