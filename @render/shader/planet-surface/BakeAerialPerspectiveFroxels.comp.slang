#include "planet-surface/AerialPerspectiveFroxelAtmosphere.slang"
#include "planet-surface/AerialPerspectiveFroxelClouds.slang"

// Single-pass forward 8-band [380, 740] nm CIE 1931 spectral aerial perspective + foreground 3D volumetric cumulus
// froxel baker (64x36x32 quadratic-depth volume, 2,304 screen rays total). Each thread marches monotonically across
// all 32 depth slices using 2nd-order Strang splitting for interleaved atmosphere + clouds.
// References: Hillaire (2020); Bruneton & Neyret (2008); Wrenninge (2012, 2013); ISO/CIE 11664-2:2022 (docs/credits.md).
#ifdef DERIVEAN_DXIL
Sampler3D<half4> volumetricCloudShapeTexture : register(t0, space0) : register(s0, space0);
Sampler3D<half4> volumetricCloudDetailTexture : register(t1, space0) : register(s1, space0);
RWTexture3D<float4> aerialInscatterOutput : register(u0, space1);
RWTexture3D<float4> aerialOpticalDepthOutput : register(u1, space1);
ConstantBuffer<AerialPerspectiveFroxelBakeUniforms> bakeUniforms : register(b0, space2);
#else
// SDL's Metal compute ABI binds uniforms before buffers and sampled textures before writable storage textures.
ConstantBuffer<AerialPerspectiveFroxelBakeUniforms> bakeUniforms;
Sampler3D<half4> volumetricCloudShapeTexture;
Sampler3D<half4> volumetricCloudDetailTexture;
RWTexture3D<float4> aerialInscatterOutput;
RWTexture3D<float4> aerialOpticalDepthOutput;
#endif

static const uint froxelWidthCount = 64u;
static const uint froxelHeightCount = 36u;
static const uint froxelDepthCount = 32u;
static const float maximumFroxelRadiance = 65000.0;
static const float maximumFroxelOpticalDepth = 32.0;

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    if (threadIdentifier.x >= froxelWidthCount || threadIdentifier.y >= froxelHeightCount) {
        return;
    }

    const bool bakeActive = bakeUniforms.localCameraUpAndActiveFlag.w > 0.5 &&
        bakeUniforms.planetRadiusAndPressureParameters.y > 0.0;
    if (!bakeActive) {
        for (uint sliceIndex = 0u; sliceIndex < froxelDepthCount; ++sliceIndex) {
            aerialInscatterOutput[uint3(threadIdentifier.xy, sliceIndex)] = float4(0.0, 0.0, 0.0, 1.0);
            aerialOpticalDepthOutput[uint3(threadIdentifier.xy, sliceIndex)] = float4(0.0, 0.0, 0.0, 1.0);
        }
        return;
    }

    const float normalizedDeviceX = (float(threadIdentifier.x) / aerialFroxelMaximumXIndex) * 2.0 - 1.0;
    const float normalizedDeviceY = 1.0 - (float(threadIdentifier.y) / aerialFroxelMaximumYIndex) * 2.0;
    const float3 viewDirectionUnit = normalize(
        bakeUniforms.localCameraLookAndMaximumDistance.xyz +
        bakeUniforms.localCameraRightAndSolarLuminosity.xyz * normalizedDeviceX +
        bakeUniforms.localCameraUpAndActiveFlag.xyz * normalizedDeviceY
    );
    const float3 rawSunDirection = bakeUniforms.localSunDirectionAndScaleHeightMeters.xyz;
    const float sunDirectionLength = length(rawSunDirection);
    const float3 sunDirectionUnit =
        sunDirectionLength > 1.0e-5 ? (rawSunDirection / sunDirectionLength) : float3(0.0, 1.0, 0.0);

    const FroxelRayAtmosphereConstants constants =
        buildFroxelRayAtmosphereConstants(bakeUniforms, viewDirectionUnit, sunDirectionUnit, sunDirectionLength);
    const float maximumDistanceMeters = max(bakeUniforms.localCameraLookAndMaximumDistance.w, 1.0);
    const FroxelCloudRayState cloudRayState = prepareFroxelCloudRayState(
        bakeUniforms, constants.unpacked, viewDirectionUnit, sunDirectionUnit, constants.planetRadiusMeters,
        constants.safeScaleHeightMeters, constants.inverseScaleHeight, constants.inverseMieScaleHeight,
        constants.atmosphereRadiusMeters, maximumDistanceMeters
    );

    const PlanetaryRayFrame rayFrame =
        buildPlanetaryRayFrame(bakeUniforms.localObserverAndSolarRadiusRadians.xyz, viewDirectionUnit);
    const float atmosphereDiscriminant =
        constants.atmosphereRadiusMeters * constants.atmosphereRadiusMeters - rayFrame.impactDistanceSquared;
    const bool intersectsAtmosphere = atmosphereDiscriminant > 0.0 &&
        (constants.unpacked.rayleighOpticalDepth550 > 1.0e-7 || constants.includeMieColumn ||
         constants.hasLocalGroundFog || constants.hasStratosphericOzone);
    const float atmosphereHalfChordMeters = intersectsAtmosphere ? sqrt(atmosphereDiscriminant) : 0.0;
    const float atmosphereStartMeters = max(rayFrame.observerProjectionMeters, -atmosphereHalfChordMeters);
    float atmosphereEndMeters = atmosphereHalfChordMeters;
    const float requestedOccluderRadiusMeters = bakeUniforms.planetRadiusAndPressureParameters.w > 0.0
        ? bakeUniforms.planetRadiusAndPressureParameters.w
        : max(constants.planetRadiusMeters - 250.0, 1.0);
    const float effectiveOccluderRadiusMeters =
        evaluateEffectiveSolidOccluderRadius(requestedOccluderRadiusMeters, rayFrame.observerRadiusMeters);
    const float planetDiscriminant =
        effectiveOccluderRadiusMeters * effectiveOccluderRadiusMeters - rayFrame.impactDistanceSquared;
    if (rayFrame.observerProjectionMeters < 0.0 && planetDiscriminant > 0.0) {
        atmosphereEndMeters = min(atmosphereEndMeters, -sqrt(planetDiscriminant));
    }

    aerialInscatterOutput[uint3(threadIdentifier.xy, 0u)] = float4(0.0, 0.0, 0.0, 1.0);
    aerialOpticalDepthOutput[uint3(threadIdentifier.xy, 0u)] = float4(0.0, 0.0, 0.0, 1.0);

    float4 accumulatedShort = float4(0.0, 0.0, 0.0, 0.0);
    float4 accumulatedLong = float4(0.0, 0.0, 0.0, 0.0);
    float3 accumulatedCloudRgb = float3(0.0, 0.0, 0.0);
    float4 transmittanceShort = float4(1.0, 1.0, 1.0, 1.0);
    float4 transmittanceLong = float4(1.0, 1.0, 1.0, 1.0);
    float3 previousAirRadianceRgb = float3(0.0, 0.0, 0.0);
    float3 previousCloudRadianceRgb = float3(0.0, 0.0, 0.0);
    float3 previousOpticalDepthRgb = float3(0.0, 0.0, 0.0);

    for (uint sliceIndex = 1u; sliceIndex < froxelDepthCount; ++sliceIndex) {
        const float sliceStartMeters =
            maximumDistanceMeters * float(sliceIndex - 1u) * float(sliceIndex - 1u) * aerialFroxelInverseMaximumSliceSquared;
        const float sliceEndMeters =
            maximumDistanceMeters * float(sliceIndex) * float(sliceIndex) * aerialFroxelInverseMaximumSliceSquared;
        const float rayLeftMeters = max(atmosphereStartMeters, rayFrame.observerProjectionMeters + sliceStartMeters);
        const float rayRightMeters = min(atmosphereEndMeters, rayFrame.observerProjectionMeters + sliceEndMeters);
        const float4 peakTransmittance = max(transmittanceShort, transmittanceLong);
        const float maximumTransmittance =
            max(max(peakTransmittance.x, peakTransmittance.y), max(peakTransmittance.z, peakTransmittance.w));
        float appliedCloudTransmittance = 1.0;
        bool sliceAppliedCloud = false;
        if (maximumTransmittance >= 1.0e-7) {
            float sliceCloudTransmittance = 1.0;
            float3 sliceCloudRadiance = float3(0.0, 0.0, 0.0);
            if (cloudRayState.active || cloudRayState.cirrusSample.nearCrossing.hitCloudDeck ||
                cloudRayState.cirrusSample.farCrossing.hitCloudDeck) {
                evaluateFroxelSliceClouds(
                    volumetricCloudShapeTexture, volumetricCloudDetailTexture, cloudRayState, constants.unpacked,
                    sliceStartMeters, sliceEndMeters, maximumTransmittance, sliceCloudTransmittance, sliceCloudRadiance
                );
            }
            const bool sliceHasCloud = sliceCloudTransmittance < 0.999999 ||
                max(sliceCloudRadiance.x, max(sliceCloudRadiance.y, sliceCloudRadiance.z)) > 0.0;
            const bool sliceHasAir = intersectsAtmosphere && rayRightMeters > rayLeftMeters;
            if (sliceHasAir && (sliceHasCloud || (rayRightMeters - rayLeftMeters) > 2500.0)) {
                const float midpointRayMeters = 0.5 * (rayLeftMeters + rayRightMeters);
                integrateFroxelSliceSubstep(
                    constants, viewDirectionUnit, sunDirectionUnit, rayFrame, rayLeftMeters, midpointRayMeters,
                    accumulatedShort, accumulatedLong, transmittanceShort, transmittanceLong
                );
                if (sliceHasCloud) {
                    accumulatedCloudRgb +=
                        projectSpectralBandEightTransmittanceToRgb(transmittanceShort, transmittanceLong) *
                        sliceCloudRadiance;
                    transmittanceShort *= sliceCloudTransmittance;
                    transmittanceLong *= sliceCloudTransmittance;
                    appliedCloudTransmittance = sliceCloudTransmittance;
                    sliceAppliedCloud = true;
                }
                integrateFroxelSliceSubstep(
                    constants, viewDirectionUnit, sunDirectionUnit, rayFrame, midpointRayMeters, rayRightMeters,
                    accumulatedShort, accumulatedLong, transmittanceShort, transmittanceLong
                );
            } else {
                if (sliceHasAir) {
                    integrateFroxelSliceSubstep(
                        constants, viewDirectionUnit, sunDirectionUnit, rayFrame, rayLeftMeters, rayRightMeters,
                        accumulatedShort, accumulatedLong, transmittanceShort, transmittanceLong
                    );
                }
                if (sliceHasCloud) {
                    accumulatedCloudRgb +=
                        projectSpectralBandEightTransmittanceToRgb(transmittanceShort, transmittanceLong) *
                        sliceCloudRadiance;
                    transmittanceShort *= sliceCloudTransmittance;
                    transmittanceLong *= sliceCloudTransmittance;
                    appliedCloudTransmittance = sliceCloudTransmittance;
                    sliceAppliedCloud = true;
                }
            }
        }
        const float3 currentAirRadianceRgb = projectSpectralBandEightRadianceToRgb(accumulatedShort, accumulatedLong);
        const float3 sliceInscatterRgb = min(
            currentAirRadianceRgb + accumulatedCloudRgb,
            float3(maximumFroxelRadiance, maximumFroxelRadiance, maximumFroxelRadiance)
        );
        const float3 sliceTransmittanceRgb =
            projectSpectralBandEightTransmittanceToRgb(transmittanceShort, transmittanceLong);
        const float3 sliceOpticalDepthRgb = min(
            -log(clamp(sliceTransmittanceRgb, float3(1.0e-7, 1.0e-7, 1.0e-7), float3(1.0, 1.0, 1.0))),
            float3(maximumFroxelOpticalDepth, maximumFroxelOpticalDepth, maximumFroxelOpticalDepth)
        );
        // Store the clear-air fraction of this slice's inscatter and optical depth in .a so horizon tail
        // extrapolation past slice 31 never extrudes foreground cloud banks out to the planetary horizon.
        float clearAirInscatterFraction = 1.0;
        float clearAirOpticalDepthFraction = 1.0;
        if (sliceAppliedCloud) {
            const float3 luminanceWeights = float3(0.2126, 0.7152, 0.0722);
            const float airInscatterDelta = max(dot(currentAirRadianceRgb - previousAirRadianceRgb, luminanceWeights), 0.0);
            const float cloudInscatterDelta =
                max(dot(accumulatedCloudRgb - previousCloudRadianceRgb, luminanceWeights), 0.0);
            const float totalInscatterDelta = airInscatterDelta + cloudInscatterDelta;
            clearAirInscatterFraction =
                totalInscatterDelta > 1.0e-7 ? saturate(airInscatterDelta / totalInscatterDelta) : 0.0;
            const float totalOpticalDepthDelta =
                max(dot(sliceOpticalDepthRgb - previousOpticalDepthRgb, luminanceWeights), 0.0);
            const float cloudOpticalDepthDelta = -log(clamp(appliedCloudTransmittance, 1.0e-7, 1.0));
            const float airOpticalDepthDelta = max(totalOpticalDepthDelta - cloudOpticalDepthDelta, 0.0);
            clearAirOpticalDepthFraction =
                totalOpticalDepthDelta > 1.0e-7 ? saturate(airOpticalDepthDelta / totalOpticalDepthDelta) : 0.0;
        }
        aerialInscatterOutput[uint3(threadIdentifier.xy, sliceIndex)] =
            float4(sliceInscatterRgb, clearAirInscatterFraction);
        aerialOpticalDepthOutput[uint3(threadIdentifier.xy, sliceIndex)] =
            float4(sliceOpticalDepthRgb, clearAirOpticalDepthFraction);
        previousAirRadianceRgb = currentAirRadianceRgb;
        previousCloudRadianceRgb = accumulatedCloudRgb;
        previousOpticalDepthRgb = sliceOpticalDepthRgb;
    }
}
