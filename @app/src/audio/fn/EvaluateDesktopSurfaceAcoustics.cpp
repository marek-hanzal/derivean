// Cohesive desktop per-frame acoustic scene evaluator (#708/#809/#721): couples Band A 3D SDF wind/overhang smoothing,
// 24-ray Auto-RT60 ray-tracing, nearby fluid sampling, continuous substrate properties, and landing/seismic/bolide
// transient dispatch into EvaluatedDesktopAudioUpdate (277 lines).
#include "audio/fn/EvaluateDesktopSurfaceAcoustics.hpp"

#include "audio/fn/SampleNearbySurfaceFluidAcoustics.hpp"
#include "surface-acoustics/fn/EvaluateAcousticDoppler.hpp"
#include "surface-acoustics/fn/EvaluateAcousticRayTracing.hpp"
#include "surface-explorer/fn/ProjectSurfaceChart.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-occlusion/fn/EvaluateSurfaceOcclusionProbe.hpp"
#include "surface-occlusion/fn/ResolvePrevailingChartWind.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::application::audio {

EvaluatedDesktopAudioUpdate evaluateDesktopSurfaceAudioUpdate(
    const PlanetFrame* frame,
    const engine::surfaceExplorer::LocalSignedDistanceCollisionField* localSignedDistanceField,
    SurfaceAudioTrackingState& trackingState, double elapsedSeconds, bool audioAudible) noexcept {
    EvaluatedDesktopAudioUpdate update{};
    if (!audioAudible || frame == nullptr || !frame->surface.active || frame->surface.mapOverlayOpen) {
        update.sceneParameters.masterVolumeGain = 0.0;
        trackingState.hasPreviousExplorerState = false;
        trackingState.hasSmoothedOcclusion = false;
        return update;
    }

    const auto& surface = frame->surface;
    const auto& explorer = surface.explorer;
    if (trackingState.lastSurfaceLandingGeneration != surface.surfaceLandingGeneration) {
        trackingState.lastSurfaceLandingGeneration = surface.surfaceLandingGeneration;
        trackingState.latestAcoustics = {};
        trackingState.hasSmoothedOcclusion = false;
        trackingState.hasPreviousExplorerState = false;
        trackingState.previousActiveSeismicWaveCount = surface.activeSeismicWaveCount;
        trackingState.lastInboundBolideEventIdentifier = 0U;
        trackingState.previousInboundBolideImpacted = false;
    }

    const double planetRadiusMeters =
        frame->status.snapshot ? frame->status.snapshot->reference.meanSurfaceRadiusMeters
                               : (frame->surfaceMap ? frame->surfaceMap->meanSurfaceRadiusMeters : 6'371'000.0);
    const double atmosphericPressureScale =
        std::max(frame->surfaceAtmosphericRendering.surfaceAtmosphericPressureScale, 0.0);
    const double atmosphericTemperatureKelvin =
        (std::isfinite(surface.surfaceSkinTemperatureKelvin) && surface.surfaceSkinTemperatureKelvin > 40.0)
            ? surface.surfaceSkinTemperatureKelvin
            : 288.15;

    const auto view =
        engine::surfaceExplorer::readSurfaceExplorerView(explorer, planetRadiusMeters, surface.relief.get());
    const double eyeElevationMeters = glm::dot(
        view.eyeMeters - engine::surfaceExplorer::projectSurfaceChart(explorer.chartMeters, planetRadiusMeters),
        view.radialUp);
    const glm::dvec3 listenerPositionChartMeters{
        explorer.chartMeters.x,
        eyeElevationMeters,
        explorer.chartMeters.y,
    };
    const glm::dvec3 listenerForwardUnit = glm::normalize(view.look);
    const glm::dvec3 listenerRightUnit = glm::normalize(view.right);
    const glm::dvec3 listenerUpUnit = glm::normalize(glm::cross(listenerRightUnit, listenerForwardUnit));

    const engine::surfaceOcclusion::SignedDistanceFieldQuery signedDistanceQuery{
        .localSignedDistanceField = localSignedDistanceField,
        .surfaceRelief = surface.relief.get(),
        .chartEast = explorer.east,
        .chartUp = explorer.up,
        .chartSouth = explorer.south,
        .planetRadiusMeters = planetRadiusMeters,
        .referenceGroundElevationMeters = surface.groundElevationMeters,
        .hasReferenceGroundPlane = true,
        .allowFarFieldReliefContinuation = false,
    };

    const std::uint64_t planetSeed =
        frame->status.snapshot ? frame->status.snapshot->planetSeed : frame->status.configuration.seed;
    const glm::dvec3 prevailingWindChart = engine::surfaceOcclusion::resolvePrevailingChartWindMetersPerSecond(
        explorer, surface.relief.get(), planetRadiusMeters, atmosphericPressureScale, planetSeed);

    // 1. Evaluate #708 3D signed-distance wind shadowing, dry overhang shelter, and 6-ray enclosure probe,
    //    then exponentially smooth (tau = 0.14 s) so foliage sway and audio transition smoothly across windbreaks.
    const auto rawOcclusion = engine::surfaceOcclusion::evaluateSurfaceOcclusionProbe(
        signedDistanceQuery, listenerPositionChartMeters, listenerForwardUnit, prevailingWindChart);
    if (!trackingState.hasSmoothedOcclusion || !(elapsedSeconds > 0.0)) {
        trackingState.latestOcclusion = rawOcclusion;
        trackingState.hasSmoothedOcclusion = true;
    } else {
        const double blendAlpha = 1.0 - std::exp(-elapsedSeconds / 0.14);
        const auto blendScalar = [blendAlpha](double previousValue, double targetValue) noexcept {
            return previousValue + (targetValue - previousValue) * blendAlpha;
        };
        const auto previous = trackingState.latestOcclusion;
        auto smoothed = rawOcclusion;
        smoothed.shelteredWindVelocityChartMetersPerSecond = previous.shelteredWindVelocityChartMetersPerSecond +
                                                             (rawOcclusion.shelteredWindVelocityChartMetersPerSecond -
                                                              previous.shelteredWindVelocityChartMetersPerSecond) *
                                                                 blendAlpha;
        smoothed.shelteredWindSpeedMetersPerSecond = glm::length(smoothed.shelteredWindVelocityChartMetersPerSecond);
        smoothed.upwindWindExposureFraction =
            blendScalar(previous.upwindWindExposureFraction, rawOcclusion.upwindWindExposureFraction);
        smoothed.overheadSkyExposureFraction =
            blendScalar(previous.overheadSkyExposureFraction, rawOcclusion.overheadSkyExposureFraction);
        smoothed.precipitationExposureFraction =
            blendScalar(previous.precipitationExposureFraction, rawOcclusion.precipitationExposureFraction);
        smoothed.enclosureFraction = blendScalar(previous.enclosureFraction, rawOcclusion.enclosureFraction);
        trackingState.latestOcclusion = smoothed;
    }

    // Continuous substrate physical parameters derived from surface state (zero hardcoded material branches).
    const double freezeFraction =
        std::clamp(surface.surfaceSeaIceFraction + surface.thermalCycle.surfaceFrostPotential * 0.5, 0.0, 1.0);
    const double ironFraction =
        surface.hasSurfaceIronMassFraction ? std::clamp(surface.surfaceIronMassFraction, 0.0, 1.0) : 0.08;
    const double shallowWaterDepthMeters = std::max(surface.surfaceWaterDepthMeters, 0.0);
    const double substrateMoistureFraction = std::clamp(
        shallowWaterDepthMeters * 4.0 + surface.thermalCycle.seasonalCryosphereMoistureSupply * 0.25, 0.0, 1.0);
    const double substratePorosityFraction = std::clamp(
        0.10 + 0.45 * freezeFraction * (1.0 - substrateMoistureFraction * 0.5) - 0.05 * ironFraction, 0.03, 0.72);
    const double substrateDensityKilogramsPerCubicMeter =
        std::clamp(2'650.0 + 1'400.0 * ironFraction - 1'550.0 * substratePorosityFraction, 550.0, 4'500.0);
    const double substrateYieldStrengthPascals =
        std::clamp(1.1e8 * std::pow(1.0 - substratePorosityFraction, 2.6), 4.0e4, 2.2e8);

    // 2. Evaluate #809 24-ray 3D signed-distance acoustic ray-tracing (Early Reflections + Eyring Auto-RT60).
    const engine::surfaceAcoustics::AcousticRayTracingConfiguration acousticConfiguration{
        .rayCount = engine::surfaceAcoustics::defaultAcousticRayCount,
        .maximumRayDistanceMeters = 48.0,
        .atmosphericTemperatureKelvin = atmosphericTemperatureKelvin,
        .atmosphericPressureScale = atmosphericPressureScale,
        .meanSurfacePorosityFraction = substratePorosityFraction,
        .meanSurfaceRoughnessFraction = 0.65,
        .meanSurfaceMoistureFraction = substrateMoistureFraction,
        .frameIndex = ++trackingState.acousticFrameCounter,
        .enableTemporalAzimuthRotation = false,
    };
    const auto rawAcousticSnapshot = engine::surfaceAcoustics::evaluateAcousticRayTracing(
        signedDistanceQuery, listenerPositionChartMeters, listenerRightUnit, listenerUpUnit, listenerForwardUnit,
        acousticConfiguration);
    trackingState.latestAcoustics = engine::surfaceAcoustics::smoothAcousticEnvironmentSnapshot(
        trackingState.latestAcoustics, rawAcousticSnapshot, elapsedSeconds, 0.14);

    // 3. Populate continuous #721 procedural audio scene parameters.
    const NearbyFluidAcousticSample nearbyFluid = sampleNearbySurfaceFluidAcoustics(
        explorer, surface.relief.get(), planetRadiusMeters, listenerRightUnit, shallowWaterDepthMeters);

    const glm::dvec3 listenerVelocityChart{
        explorer.horizontalVelocityMetersPerSecond.x,
        explorer.radialVelocityMetersPerSecond,
        explorer.horizontalVelocityMetersPerSecond.y,
    };
    const double horizontalSpeedMetersPerSecond = glm::length(explorer.horizontalVelocityMetersPerSecond);
    const double totalAirSpeedMetersPerSecond = glm::length(listenerVelocityChart);

    auto& parameters = update.sceneParameters;
    parameters.atmosphericPressureScale = atmosphericPressureScale;
    parameters.atmosphericTemperatureKelvin = atmosphericTemperatureKelvin;
    parameters.unoccludedWindSpeedMetersPerSecond = trackingState.latestOcclusion.unoccludedWindSpeedMetersPerSecond;
    parameters.shelteredWindSpeedMetersPerSecond = trackingState.latestOcclusion.shelteredWindSpeedMetersPerSecond;
    parameters.upwindWindExposureFraction = trackingState.latestOcclusion.upwindWindExposureFraction;
    parameters.enclosureFraction = trackingState.latestAcoustics.enclosureFraction;
    parameters.listenerAirSpeedMetersPerSecond = totalAirSpeedMetersPerSecond;
    parameters.fluidDischargeCubicMetersPerSecond = nearbyFluid.dischargeCubicMetersPerSecond;
    parameters.fluidSurfaceSpeedMetersPerSecond = nearbyFluid.speedMetersPerSecond;
    parameters.fluidDepthMeters = nearbyFluid.depthMeters;
    parameters.fluidBreakingFoamFraction = nearbyFluid.foamFraction;
    parameters.fluidWaveExposureFraction = nearbyFluid.waveExposureFraction;
    parameters.fluidDensityKilogramsPerCubicMeter = nearbyFluid.fluidDensityKilogramsPerCubicMeter;
    parameters.fluidSourceDistanceMeters = nearbyFluid.distanceMeters;
    parameters.fluidSourceStereoPan = nearbyFluid.stereoPan;
    parameters.groundedStrideSpeedMetersPerSecond = explorer.grounded ? horizontalSpeedMetersPerSecond : 0.0;
    parameters.listenerGrounded = explorer.grounded;
    parameters.listenerFlying = explorer.flying;
    parameters.substrateDensityKilogramsPerCubicMeter = substrateDensityKilogramsPerCubicMeter;
    parameters.substrateYieldStrengthPascals = substrateYieldStrengthPascals;
    parameters.substratePorosityFraction = substratePorosityFraction;
    parameters.substrateMoistureFraction = substrateMoistureFraction;
    parameters.substrateShallowFluidDepthMeters = std::min(shallowWaterDepthMeters, 0.35);
    parameters.masterVolumeGain = 0.85;
    parameters.acousticEnvironment = trackingState.latestAcoustics;

    // 4. Detect physical transient events: player jump/fall landing, seismic shock, and inbound bolide sonic boom.
    if (trackingState.hasPreviousExplorerState && !explorer.flying && !trackingState.previousGrounded &&
        explorer.grounded && trackingState.previousRadialVelocityMetersPerSecond < -1.6 &&
        update.solidImpactCount < maximumDesktopAudioEventsPerFrame) {
        const double landingSpeed = std::abs(trackingState.previousRadialVelocityMetersPerSecond);
        update.solidImpacts[update.solidImpactCount++] = engine::proceduralAudio::SolidImpactEvent{
            .impactImpulseNewtonSeconds = 18.0 + landingSpeed * 8.5,
            .objectMassKilograms = 75.0,
            .objectRadiusMeters = 0.30,
            .densityKilogramsPerCubicMeter = substrateDensityKilogramsPerCubicMeter,
            .yieldStrengthPascals = substrateYieldStrengthPascals,
            .porosityFraction = substratePorosityFraction,
            .moistureFraction = substrateMoistureFraction,
            .shallowFluidDepthMeters = parameters.substrateShallowFluidDepthMeters,
            .distanceMeters = 1.65,
            .stereoPan = 0.0,
            .dopplerPitchRatio = 1.0,
            .isFootstepContact = true,
            .eventSeed = ++trackingState.eventSeedCounter,
        };
    }
    trackingState.hasPreviousExplorerState = true;
    trackingState.previousGrounded = explorer.grounded;
    trackingState.previousRadialVelocityMetersPerSecond = explorer.radialVelocityMetersPerSecond;

    if (surface.activeSeismicWaveCount > trackingState.previousActiveSeismicWaveCount &&
        update.shockWaveCount < maximumDesktopAudioEventsPerFrame) {
        const double magnitude = std::max(surface.latestSeismicMagnitude, 2.5);
        const double blastEnergyJoules = std::pow(10.0, std::clamp(magnitude * 1.3 + 3.0, 6.0, 11.0));
        update.shockWaves[update.shockWaveCount++] = engine::proceduralAudio::AtmosphericShockWaveEvent{
            .blastEnergyJoules = blastEnergyJoules,
            .propagationDistanceMeters = 180.0,
            .channelLengthMeters = 520.0,
            .atmosphericPressureScale =
                explorer.grounded ? std::max(atmosphericPressureScale, 0.18) : atmosphericPressureScale,
            .speedOfSoundMetersPerSecond = trackingState.latestAcoustics.speedOfSoundMetersPerSecond,
            .stereoPan = 0.0,
            .includeSupersonicCrack = false,
            .eventSeed = ++trackingState.eventSeedCounter,
        };
    }
    trackingState.previousActiveSeismicWaveCount = surface.activeSeismicWaveCount;

    if (surface.activeInboundBolide.has_value()) {
        const auto& warning = *surface.activeInboundBolide;
        if (trackingState.lastInboundBolideEventIdentifier != warning.forecast.eventIdentifier) {
            trackingState.lastInboundBolideEventIdentifier = warning.forecast.eventIdentifier;
            trackingState.previousInboundBolideImpacted = false;
        }
        if (!trackingState.previousInboundBolideImpacted && warning.remainingSeconds <= 0.15 &&
            update.shockWaveCount < maximumDesktopAudioEventsPerFrame) {
            trackingState.previousInboundBolideImpacted = true;
            const double bolideDistanceMeters = std::max(warning.surfaceDistanceMeters, 45.0);
            const glm::dvec3 impactWorldUnit{warning.forecast.impactDirectionUnit.coordinateX,
                                             warning.forecast.impactDirectionUnit.coordinateY,
                                             warning.forecast.impactDirectionUnit.coordinateZ};
            const glm::dvec3 impactChartDirection{
                glm::dot(impactWorldUnit, explorer.east),
                glm::dot(impactWorldUnit, explorer.up),
                glm::dot(impactWorldUnit, explorer.south),
            };
            const glm::dvec3 impactHorizontal = glm::dvec3{impactChartDirection.x, 0.0, impactChartDirection.z};
            const double horizontalLength = glm::length(impactHorizontal);
            const glm::dvec3 bolideHorizontalUnit =
                horizontalLength > 1.0e-6 ? (impactHorizontal / horizontalLength) : listenerForwardUnit;
            const glm::dvec3 bolidePositionChart =
                listenerPositionChartMeters + bolideHorizontalUnit * bolideDistanceMeters + glm::dvec3{0.0, 25.0, 0.0};
            const glm::dvec3 bolideVelocityChart =
                glm::normalize(-bolideHorizontalUnit * std::cos(warning.forecast.impactAngleRadians) -
                               glm::dvec3{0.0, std::sin(warning.forecast.impactAngleRadians), 0.0}) *
                warning.forecast.surfaceImpactSpeedMetersPerSecond;
            const auto dopplerSample = engine::surfaceAcoustics::evaluateAcousticDoppler(
                bolidePositionChart, bolideVelocityChart, listenerPositionChartMeters, listenerVelocityChart,
                listenerRightUnit, trackingState.latestOcclusion.shelteredWindVelocityChartMetersPerSecond,
                trackingState.latestAcoustics.speedOfSoundMetersPerSecond, atmosphericPressureScale, 25.0);
            update.shockWaves[update.shockWaveCount++] = engine::proceduralAudio::AtmosphericShockWaveEvent{
                .blastEnergyJoules = std::max(warning.forecast.kineticEnergyJoules * 1.0e-5, 4.0e7),
                .propagationDistanceMeters = bolideDistanceMeters,
                .channelLengthMeters = std::clamp(bolideDistanceMeters * 0.75, 180.0, 1'800.0),
                .atmosphericPressureScale = atmosphericPressureScale,
                .speedOfSoundMetersPerSecond = trackingState.latestAcoustics.speedOfSoundMetersPerSecond,
                .stereoPan = dopplerSample.stereoPan,
                .includeSupersonicCrack = dopplerSample.supersonicApproach || warning.forecast.airburstOccurred,
                .eventSeed = warning.forecast.eventIdentifier ^ (++trackingState.eventSeedCounter),
            };
        }
    }

    return update;
}

} // namespace derivean::application::audio
