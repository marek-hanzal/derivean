// The complete horizon-column inspection evaluates terrain, material properties and rate fields for one geographic sample (254 lines).
#include "horizon/fn/InspectPlanetaryHorizon.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/inspection/fn/SampleContinuousPlanet.hpp"
#include "math/type/Vector3Double.hpp"
#include "planet/type/PlanetContinuousSample.hpp"
#include "voxel/constant/VoxelConstants.hpp"
#include "horizon/fn/ComputePlanetarySurfaceReliefEnvelope.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "gpu/type/GpuSurfaceProbeResult.hpp"
#include "horizon/type/SurfaceReliefEnvelope.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::world {

voxel::VoxelColumnSample inspectPlanetaryHorizon(
    const SimulationWorldState& worldState,
    const gpu::GpuSurfaceProbeResult& probeResult,
    float viewportAspectRatio,
    bool localDomainsVisible
) noexcept {
    // Physically displaced 1:1 planet horizon fallback strictly beyond Domain 3 (+-16.3 km, #107).
    // Never accepts a reference-sphere exit root when standing inside a depression or aiming into sky.
    const camera::CameraRay crosshairRay = camera::computeCameraRayFromNormalizedScreen(
        worldState.cameraState,
        camera::ViewMode::SurfaceVoxels,
        viewportAspectRatio,
        0.5f,
        0.5f
    );
    const double planetRadius = std::max(worldState.planetConfiguration.planetRadiusMeters, 1.0);
    const double originEastMeters = static_cast<double>(crosshairRay.origin.x);
    const double originHeightMeters = static_cast<double>(crosshairRay.origin.y);
    const double originUpFromPlanetCenterMeters = originHeightMeters + planetRadius;
    const double originSouthMeters = static_cast<double>(crosshairRay.origin.z);
    const double directionEast = static_cast<double>(crosshairRay.directionUnit.x);
    const double directionUp = static_cast<double>(crosshairRay.directionUnit.y);
    const double directionSouth = static_cast<double>(crosshairRay.directionUnit.z);

    // Exclude Domain 3's active horizontal footprint while local domains D0..D3 are rendered (altitude <= 40 km),
    // sharing the exact visibility predicate with WorldRenderer and the GPU probe branch above. Above 40 km
    // D0..D3 are hidden so full-sphere planetary horizon rays start at 0 m even within the 45 km probe range (#120).
    const double startingEastMeters = originEastMeters;
    const double startingNorthMeters = -originSouthMeters;
    const double directionEastAlongMap = directionEast;
    const double directionNorth = -directionSouth;
    double firstRayDistanceMeters = 0.0;
    if (localDomainsVisible) {
        const double outerDomainCenterEastMeters = -static_cast<double>(probeResult.domain3RemainderEastMeters);
        const double outerDomainCenterNorthMeters = -static_cast<double>(probeResult.domain3RemainderNorthMeters);
        const double outerDomainHalfExtentMeters = gpu::gpuSurfaceHorizonClipHalfExtentMeters;
        const double outerDomainMinimumEastMeters = outerDomainCenterEastMeters - outerDomainHalfExtentMeters;
        const double outerDomainMaximumEastMeters = outerDomainCenterEastMeters + outerDomainHalfExtentMeters;
        const double outerDomainMinimumNorthMeters = outerDomainCenterNorthMeters - outerDomainHalfExtentMeters;
        const double outerDomainMaximumNorthMeters = outerDomainCenterNorthMeters + outerDomainHalfExtentMeters;
        if (startingEastMeters > outerDomainMinimumEastMeters && startingEastMeters < outerDomainMaximumEastMeters && startingNorthMeters > outerDomainMinimumNorthMeters && startingNorthMeters < outerDomainMaximumNorthMeters) {
            const double eastBoundaryRayDistanceMeters = (std::abs(directionEastAlongMap) > 1.0e-9)
                ? (((directionEastAlongMap > 0.0 ? outerDomainMaximumEastMeters : outerDomainMinimumEastMeters) - startingEastMeters) / directionEastAlongMap)
                : 1.0e30;
            const double northBoundaryRayDistanceMeters = (std::abs(directionNorth) > 1.0e-9)
                ? (((directionNorth > 0.0 ? outerDomainMaximumNorthMeters : outerDomainMinimumNorthMeters) - startingNorthMeters) / directionNorth)
                : 1.0e30;
            firstRayDistanceMeters = std::min(eastBoundaryRayDistanceMeters, northBoundaryRayDistanceMeters);
        }
    }

    // Analytic ray-sphere bracket against the derived planetary relief shell [R + minElev, R + maxElev] (#120).
    // Units: meters; reference datum: 0 m == planetRadiusMeters. Valid for all supported SurfaceVoxels flight
    // altitudes (0 .. gpuSurfaceMaxFlyAltitudeMeters = 30,000 km) and planetary configurations whose geometric
    // limb distance stays within gpuSurfaceRenderFarPlaneMeters (60,000 km).
    // Measurable CPU cost cap: 0 planet samples for true-sky rays missing the outer relief sphere;
    // at most 1 + kHorizonRayMarchMaxSteps (64) + kHorizonRayBisectionIterations (10) = 75 samples worst-case.
    const SurfaceReliefEnvelope reliefEnvelope = computePlanetarySurfaceReliefEnvelope(worldState);
    const double maxReliefMeters = reliefEnvelope.maxSurfaceElevationMeters;
    const double minReliefMeters = reliefEnvelope.minSurfaceElevationMeters;
    const double rayOriginDirectionDotMeters = originEastMeters * directionEast + originUpFromPlanetCenterMeters * directionUp + originSouthMeters * directionSouth;
    const double originToOuterShellSquaredMeters =
        (originEastMeters * originEastMeters + originSouthMeters * originSouthMeters) +
        (originHeightMeters - maxReliefMeters) * (2.0 * planetRadius + originHeightMeters + maxReliefMeters);
    const double outerShellDiscriminant = rayOriginDirectionDotMeters * rayOriginDirectionDotMeters - originToOuterShellSquaredMeters;

    const double originToInnerShellSquaredMeters =
        (originEastMeters * originEastMeters + originSouthMeters * originSouthMeters) +
        (originHeightMeters - minReliefMeters) * (2.0 * planetRadius + originHeightMeters + minReliefMeters);
    const double reliefShellChordSquared =
        (maxReliefMeters - minReliefMeters) * (2.0 * planetRadius + maxReliefMeters + minReliefMeters);
    const double geometricHorizonLimitMeters =
        std::sqrt(std::max(0.0, originToInnerShellSquaredMeters)) + std::sqrt(std::max(0.0, reliefShellChordSquared));
    const double maxReachableRayDistanceMeters =
        std::min(geometricHorizonLimitMeters, gpu::gpuSurfaceRenderFarPlaneMeters);

    if (firstRayDistanceMeters < maxReachableRayDistanceMeters && outerShellDiscriminant >= 0.0) {
        const double outerShellRootMeters = std::sqrt(outerShellDiscriminant);
        const double outerShellEntryDistanceMeters = -rayOriginDirectionDotMeters - outerShellRootMeters;
        const double outerShellExitDistanceMeters = -rayOriginDirectionDotMeters + outerShellRootMeters;
        const double beginRayDistanceMeters = std::max(firstRayDistanceMeters, outerShellEntryDistanceMeters);
        double endRayDistanceMeters = std::min(outerShellExitDistanceMeters, maxReachableRayDistanceMeters);

        const double innerShellDiscriminant = rayOriginDirectionDotMeters * rayOriginDirectionDotMeters - originToInnerShellSquaredMeters;
        if (innerShellDiscriminant >= 0.0) {
            const double innerShellEntryDistanceMeters = -rayOriginDirectionDotMeters - std::sqrt(innerShellDiscriminant);
            if (innerShellEntryDistanceMeters > beginRayDistanceMeters) {
                endRayDistanceMeters = std::min(endRayDistanceMeters, innerShellEntryDistanceMeters);
            }
        }

        if (endRayDistanceMeters > beginRayDistanceMeters) {
            auto evaluateHorizonClearance = [&](
                double rayDistanceMeters,
                simulation::planet::PlanetContinuousSample& planetSample,
                double& sampleEastMeters,
                double& sampleNorthMeters
            ) noexcept -> double {
                const double eastMeters = originEastMeters + directionEast * rayDistanceMeters;
                const double northMeters = -(originSouthMeters + directionSouth * rayDistanceMeters);
                const double heightMeters = originHeightMeters + directionUp * rayDistanceMeters;
                const double upFromPlanetCenterMeters = planetRadius + heightMeters;
                const double squaredRadialAltitudeNumerator = eastMeters * eastMeters + northMeters * northMeters + heightMeters * (2.0 * planetRadius + heightMeters);
                const double distanceFromPlanetCenterMeters = std::sqrt(eastMeters * eastMeters + northMeters * northMeters + upFromPlanetCenterMeters * upFromPlanetCenterMeters);
                const double rayAltitudeMeters = squaredRadialAltitudeNumerator / (distanceFromPlanetCenterMeters + planetRadius);
                const simulation::math::Vector3Double hitDirection = simulation::math::normalizeVector(
                    simulation::math::addVectors(
                        simulation::math::addVectors(
                            simulation::math::scaleVector(worldState.surfaceAnchor.eastAxis, eastMeters),
                            simulation::math::scaleVector(worldState.surfaceAnchor.northAxis, northMeters)
                        ),
                        simulation::math::scaleVector(worldState.surfaceAnchor.upAxis, upFromPlanetCenterMeters)
                    )
                );
                planetSample = simulation::planet::samplePlanetContinuousAtDirection(
                    worldState.planetGrid,
                    worldState.planetConfiguration,
                    worldState.currentPlanetState,
                    hitDirection
                );
                sampleEastMeters = eastMeters;
                sampleNorthMeters = northMeters;
                return rayAltitudeMeters - planetSample.surfaceElevationOffsetMeters;
            };

            bool foundHorizonHit = false;
            double hitEast = 0.0;
            double hitNorth = 0.0;
            simulation::planet::PlanetContinuousSample hitPlanetSample{};

            double previousRayDistanceMeters = beginRayDistanceMeters;
            double previousEastMeters = 0.0;
            double previousNorthMeters = 0.0;
            simulation::planet::PlanetContinuousSample previousSample{};
            double previousClearanceMeters = evaluateHorizonClearance(previousRayDistanceMeters, previousSample, previousEastMeters, previousNorthMeters);
            // Never treat an already-underground D3 exit boundary (previousClearanceMeters <= 0 at beginRayDistanceMeters)
            // as a planetary surface intersection: only genuine above-to-below crossings along
            // the planetary ray beyond D3 qualify as valid horizon hits (#120).
            constexpr int kHorizonRayMarchMaxSteps = 64;
            constexpr int kHorizonRayBisectionIterations = 10;
            // When entering the relief shell from outside (e.g. high altitude / orbital space), step
            // uniformly across [outerShellEntryDistanceMeters, endRayDistanceMeters] so grazing limb rays keep <= ~3 m chord sagitta;
            // when starting inside the shell near D3, cluster quadratically near firstRayDistanceMeters.
            const bool startsOutsideReliefShell = (outerShellEntryDistanceMeters >= firstRayDistanceMeters);
            for (int stepIndex = 1; stepIndex <= kHorizonRayMarchMaxSteps; ++stepIndex) {
                const double stepFraction = static_cast<double>(stepIndex) / static_cast<double>(kHorizonRayMarchMaxSteps);
                const double weight = startsOutsideReliefShell ? stepFraction : (stepFraction * stepFraction);
                const double currentRayDistanceMeters = beginRayDistanceMeters + (endRayDistanceMeters - beginRayDistanceMeters) * weight;
                double currentEastMeters = 0.0;
                double currentNorthMeters = 0.0;
                simulation::planet::PlanetContinuousSample currentSample{};
                const double currentClearanceMeters =
                    evaluateHorizonClearance(currentRayDistanceMeters, currentSample, currentEastMeters, currentNorthMeters);
                if (previousClearanceMeters > 0.0 && currentClearanceMeters <= 0.0) {
                    double lowerRayDistanceMeters = previousRayDistanceMeters;
                    double upperRayDistanceMeters = currentRayDistanceMeters;
                    for (int iteration = 0; iteration < kHorizonRayBisectionIterations; ++iteration) {
                        const double midpointRayDistanceMeters = 0.5 * (lowerRayDistanceMeters + upperRayDistanceMeters);
                        double midpointEastMeters = 0.0;
                        double midpointNorthMeters = 0.0;
                        simulation::planet::PlanetContinuousSample midpointSample{};
                        const double midpointClearanceMeters =
                            evaluateHorizonClearance(midpointRayDistanceMeters, midpointSample, midpointEastMeters, midpointNorthMeters);
                        if (midpointClearanceMeters <= 0.0) {
                            upperRayDistanceMeters = midpointRayDistanceMeters;
                            hitEast = midpointEastMeters;
                            hitNorth = midpointNorthMeters;
                            hitPlanetSample = midpointSample;
                        } else {
                            lowerRayDistanceMeters = midpointRayDistanceMeters;
                        }
                    }
                    if (upperRayDistanceMeters == currentRayDistanceMeters) {
                        hitEast = currentEastMeters;
                        hitNorth = currentNorthMeters;
                        hitPlanetSample = currentSample;
                    }
                    foundHorizonHit = true;
                    break;
                }
                previousRayDistanceMeters = currentRayDistanceMeters;
                previousClearanceMeters = currentClearanceMeters;
            }

            if (foundHorizonHit) {
                const double surfaceHeightMeters = hitPlanetSample.surfaceElevationOffsetMeters;
                const std::int64_t totalSixteenths =
                    static_cast<std::int64_t>(std::floor(surfaceHeightMeters / voxel::surfaceLayerStepMeters));
                const std::int32_t voxelTopIndex = static_cast<std::int32_t>(totalSixteenths >> 4);
                const std::uint8_t sixteenths = static_cast<std::uint8_t>(totalSixteenths & 15);

                voxel::VoxelColumnSample sample{};
                sample.hasValidHit = true;
                sample.localEastMeters = hitEast;
                sample.localNorthMeters = hitNorth;
                sample.integerVoxelTopIndex = voxelTopIndex;
                sample.surfaceLayerSixteenths = sixteenths;
                sample.surfaceLayerMillimeters =
                    static_cast<double>(sixteenths) * voxel::surfaceLayerStepMeters * 1000.0;
                sample.quantizedSurfaceHeightMeters =
                    static_cast<double>(voxelTopIndex) * voxel::voxelSizeMeters +
                    static_cast<double>(sixteenths) * voxel::surfaceLayerStepMeters;
                sample.continuousSurfaceHeightMeters = surfaceHeightMeters;
                sample.materialIdentifier = hitPlanetSample.materialIdentifier;
                sample.fluidDepthMeters = hitPlanetSample.fluidDepthMeters;
                sample.bedrockElevationMeters = hitPlanetSample.bedrockElevationMeters;
                sample.temperatureKelvin = hitPlanetSample.temperatureKelvin;
                sample.solidFraction = hitPlanetSample.solidFraction;
                sample.densityKilogramsPerCubicMeter =
                    simulation::material::computeMaterialDensityKilogramsPerCubicMeter(
                        sample.materialIdentifier,
                        sample.temperatureKelvin
                    );
                sample.viscosityPascalSeconds =
                    simulation::material::computeSuspensionDynamicViscosityPascalSeconds(
                        sample.materialIdentifier,
                        sample.temperatureKelvin,
                        sample.solidFraction
                    );
                sample.flowEastMetersPerSecond = hitPlanetSample.flowEastMetersPerSecond;
                sample.flowNorthMetersPerSecond = hitPlanetSample.flowNorthMetersPerSecond;
                sample.flowSpeedMetersPerSecond = hitPlanetSample.flowSpeedMetersPerSecond;
                sample.depthRateMetersPerSecond = hitPlanetSample.depthRateMetersPerSecond;
                sample.temperatureRateKelvinPerSecond = hitPlanetSample.temperatureRateKelvinPerSecond;
                return sample;
            }
        }
    }
    return {};
}

} // namespace derivean::engine::world
