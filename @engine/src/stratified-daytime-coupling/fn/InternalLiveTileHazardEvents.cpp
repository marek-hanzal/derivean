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

} // namespace

void appendIdempotentBolideExcavationsForTile(const StratifiedMatterVolumeTile& tile,
                                              const surfaceBolides::LiveBolideCraterLedger* craterLedger,
                                              const StratifiedDaytimeSessionState& sessionState,
                                              StratifiedDaytimeStepParameters& parameters,
                                              PendingTileEventApplications& pendingApplicationsOut) {
    if (craterLedger == nullptr || !(tile.planetRadiusMeters > 0.0)) {
        return;
    }
    const std::size_t craterCount = craterLedger->craters.size();
    for (std::size_t craterIndex = 0U; craterIndex < craterCount; ++craterIndex) {
        const auto& edit = craterLedger->craters[craterIndex];
        if (edit.eventIdentifier == 0U || !(edit.crater.rimRadiusMeters > 0.0F) ||
            !(edit.crater.excavationDepthMeters > 0.0F)) {
            continue;
        }
        const StratifiedEventTileApplicationKey applicationKey{
            .eventIdentifier = edit.eventIdentifier,
            .tileKey = tile.key,
        };
        if (sessionState.appliedBolideCraterEvents.contains(applicationKey)) {
            continue;
        }
        const glm::dvec3 rawDirection{static_cast<double>(edit.crater.centerDirectionX),
                                      static_cast<double>(edit.crater.centerDirectionY),
                                      static_cast<double>(edit.crater.centerDirectionZ)};
        const double directionLength = glm::length(rawDirection);
        if (!std::isfinite(directionLength) || directionLength <= 1.0e-12) {
            continue;
        }
        const glm::dvec3 craterDirection = rawDirection / directionLength;
        const double alignment = glm::dot(craterDirection, tile.centerDirectionUnit);
        if (!(alignment > 0.5)) {
            continue;
        }
        const double scaleMeters = tile.planetRadiusMeters / alignment;
        const double localEastMeters = tile.volume.originEastMeters + tile.halfExtentEastMeters +
                                       scaleMeters * glm::dot(craterDirection, tile.eastAxisUnit);
        const double localNorthMeters = tile.volume.originNorthMeters + tile.halfExtentNorthMeters +
                                        scaleMeters * glm::dot(craterDirection, tile.northAxisUnit);
        const double outerEffectRadiusMeters =
            static_cast<double>(edit.crater.rimRadiusMeters) * defaultImpactorEjectaRimOuterRadiusMultiplier;
        if (distanceToTileLocalRectangleMeters(tile, localEastMeters, localNorthMeters) > outerEffectRadiusMeters) {
            continue;
        }
        parameters.impactorExcavations.push_back(ImpactorExcavationSpecification{
            .impactCenterEastMeters = localEastMeters,
            .impactCenterNorthMeters = localNorthMeters,
            .transientCavityRadiusMeters = static_cast<double>(edit.crater.rimRadiusMeters),
            .transientCavityDepthMeters = static_cast<double>(edit.crater.excavationDepthMeters),
            .impactThermalHeatingKelvin =
                std::max(0.0, edit.peakShockFloorTemperatureKelvin - edit.ambientFloorTemperatureKelvin),
        });
        pendingApplicationsOut.bolideCraterKeys.push_back(applicationKey);
    }
}

void appendIdempotentSeismicForcingForTile(const StratifiedMatterVolumeTile& tile,
                                           const seismicMechanics::LiveSeismicSystem* liveSeismicSystem,
                                           const StratifiedDaytimeSessionState& sessionState,
                                           StratifiedDaytimeStepParameters& parameters,
                                           PendingTileEventApplications& pendingApplicationsOut) {
    if (liveSeismicSystem == nullptr || liveSeismicSystem->activeWaves.empty()) {
        return;
    }
    constexpr double minimumEffectiveGroundAccelerationMetersPerSecondSquared = 0.05;
    constexpr double shearModulusReferencePascals = 3.0e10;
    constexpr double nearFieldAttenuationCutoffMeters = 500.0;
    double accumulatedPeakHorizontal = 0.0;
    double accumulatedPeakVertical = 0.0;
    double accumulatedDynamicShearStressPascals = 0.0;
    double strongestWaveEffectivePeak = 0.0;

    for (const auto& wave : liveSeismicSystem->activeWaves) {
        if (wave.eventIdentifier == 0U) {
            continue;
        }
        const auto motion = seismicMechanics::evaluateSingleSeismicWaveMotion(
            wave, liveSeismicSystem->currentTimestamp, tile.centerDirectionUnit, tile.eastAxisUnit,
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
        if (const auto iterator = sessionState.appliedSeismicWavePeakAccelerations.find(applicationKey);
            iterator != sessionState.appliedSeismicWavePeakAccelerations.end() &&
            effectivePeak <= iterator->second * 1.05) {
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
