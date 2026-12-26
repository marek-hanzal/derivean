#include "surface-detail-textures/fn/GenerateSedimentaryDetailLayers.hpp"

#include "surface-detail-textures/constant/SurfaceDetailTextureConstants.hpp"
#include "surface-detail-textures/fn/SamplePeriodicDetailNoise.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>

namespace derivean::render::world {

SurfaceDetailHeightField generateStratifiedSandstoneDetailField() {
    SurfaceDetailHeightField field = allocateSurfaceDetailHeightField(11.0f, 16.5f, 9.5f);

    const PeriodicGradientLattice2d bedWarpLow = buildPeriodicGradientLattice2d(4, 8, 21107U);
    const PeriodicGradientLattice2d bedWarpFine = buildPeriodicGradientLattice2d(12, 16, 22111U);
    const PeriodicGradientLattice2d laminaDetail = buildPeriodicGradientLattice2d(12, 36, 23117U);
    const PeriodicGradientLattice2d sandGrainCoarse = buildPeriodicGradientLattice2d(64, 64, 24121U);
    const PeriodicGradientLattice2d sandGrainFine = buildPeriodicGradientLattice2d(128, 128, 25127U);
    const PeriodicVoronoiLattice2d orthogonalJoints = buildPeriodicVoronoiLattice2d(8, 4, 0.36f, 26141U);

    constexpr int bedCount = 12;
    std::array<float, bedCount> bedHardness{};
    std::array<float, bedCount> bedJointShift{};
    std::array<float, bedCount> bedCrossSlant{};
    std::array<float, bedCount> bedTone{};
    for (int bedIndex = 0; bedIndex < bedCount; ++bedIndex) {
        const std::uint32_t bedKey = static_cast<std::uint32_t>(bedIndex) * 977U + 27191U;
        bedHardness[bedIndex] = 0.45f + 0.55f * hashSurfaceDetailUnitFloat(bedKey + 3U);
        bedJointShift[bedIndex] = hashSurfaceDetailUnitFloat(bedKey + 17U);
        bedCrossSlant[bedIndex] = (bedIndex % 2 == 0) ? 1.0f : -1.0f;
        bedTone[bedIndex] = hashSurfaceDetailUnitFloat(bedKey + 31U);
    }

    constexpr float twoPi = 2.0f * std::numbers::pi_v<float>;

    evaluatePeriodicSurfaceDetailGrid([&](std::size_t texelIndex, float normalizedX, float normalizedY) {
        const float macroWarp = samplePeriodicGradientNoise2d(bedWarpLow, normalizedX, normalizedY) * 0.38f +
                                samplePeriodicGradientNoise2d(bedWarpFine, normalizedX, normalizedY) * 0.11f;
        const float bedCoordinate = (normalizedY + 0.37f) * static_cast<float>(bedCount) + macroWarp;
        const int flooredBed = static_cast<int>(std::floor(bedCoordinate));
        const int bedIndex = ((flooredBed % bedCount) + bedCount) % bedCount;
        const float bedFraction = bedCoordinate - static_cast<float>(flooredBed);

        const float hardness = bedHardness[bedIndex];
        // C1-continuous recessed shale parting at both ends (0 and 1) with an asymmetric steep overhang crest above.
        const float partingGroove =
            std::max(1.0f - smoothstepRange(0.02f, 0.14f, bedFraction), smoothstepRange(0.90f, 0.995f, bedFraction));
        const float upperDropIntoParting = 1.0f - smoothstepRange(0.86f, 0.99f, bedFraction);
        const float ledgeProfile = smoothstepRange(0.05f, 0.18f, bedFraction) * upperDropIntoParting;
        const float overhangCrest =
            smoothstepRange(0.12f, 0.21f, bedFraction) * (1.0f - smoothstepRange(0.21f, 0.36f, bedFraction));

        // Cross-bedded fine laminae dipping gently within each sandstone bed.
        const float crossPhase = normalizedY * 42.0f + normalizedX * 6.0f * bedCrossSlant[bedIndex] + macroWarp * 1.4f;
        const float crossLaminae = std::sin(twoPi * crossPhase) * 0.055f +
                                   samplePeriodicGradientNoise2d(laminaDetail, normalizedX, normalizedY) * 0.045f;

        // Vertical orthogonal fracture joints staggered per stratum so joints terminate cleanly at bedding breaks.
        const PeriodicDetailVoronoiSample joint =
            samplePeriodicVoronoi2d(orthogonalJoints, normalizedX + bedJointShift[bedIndex], normalizedY + 0.23f);
        const float verticalJointCut = (1.0f - smoothstepRange(0.012f, 0.068f, joint.edgeDistance)) * ledgeProfile;

        const float sandGrain = samplePeriodicGradientNoise2d(sandGrainCoarse, normalizedX, normalizedY) * 0.65f +
                                samplePeriodicGradientNoise2d(sandGrainFine, normalizedX, normalizedY) * 0.35f;

        const float heightSample = 0.14f + ledgeProfile * (0.52f + hardness * 0.36f) + crossLaminae * ledgeProfile +
                                   sandGrain * 0.045f - partingGroove * 0.26f - verticalJointCut * 0.34f;

        const float albedoSample = 0.50f + (bedTone[bedIndex] - 0.5f) * 0.24f * ledgeProfile +
                                   crossLaminae * 1.15f * ledgeProfile + overhangCrest * 0.09f + sandGrain * 0.055f -
                                   partingGroove * 0.28f - verticalJointCut * 0.16f;
        const float roughnessSample =
            0.54f + sandGrain * 0.14f - overhangCrest * 0.10f + partingGroove * 0.18f + verticalJointCut * 0.12f;

        const float jointRimWear = smoothstepRange(0.045f, 0.090f, joint.edgeDistance) *
                                   (1.0f - smoothstepRange(0.090f, 0.15f, joint.edgeDistance));

        field.heightValues[texelIndex] = heightSample;
        field.albedoModulationValues[texelIndex] = std::clamp(albedoSample, 0.08f, 0.92f);
        field.roughnessOffsetValues[texelIndex] = std::clamp(roughnessSample, 0.15f, 0.92f);
        field.extraEdgeWearValues[texelIndex] =
            std::clamp(overhangCrest * (0.55f + 0.40f * hardness) + jointRimWear * 0.35f, 0.0f, 1.0f);
        field.extraCreviceOcclusionValues[texelIndex] =
            std::clamp(1.0f - partingGroove * 0.72f - verticalJointCut * 0.45f, 0.20f, 1.0f);
    });
    return field;
}

SurfaceDetailHeightField generateKarstLimestoneDetailField() {
    SurfaceDetailHeightField field = allocateSurfaceDetailHeightField(11.0f, 15.5f, 10.5f);

    const PeriodicGradientLattice2d fluteWarp = buildPeriodicGradientLattice2d(8, 4, 31121U);
    const PeriodicGradientLattice2d flutePrimary = buildPeriodicGradientLattice2d(18, 3, 32141U);
    const PeriodicGradientLattice2d fluteSecondary = buildPeriodicGradientLattice2d(36, 6, 33151U);
    const PeriodicGradientLattice2d styloliteMacro = buildPeriodicGradientLattice2d(6, 6, 34157U);
    const PeriodicGradientLattice2d styloliteTeeth = buildPeriodicGradientLattice2d(32, 6, 35171U);
    const PeriodicGradientLattice2d limestoneGrain = buildPeriodicGradientLattice2d(72, 72, 36187U);

    const PeriodicVoronoiLattice2d karstBlocks = buildPeriodicVoronoiLattice2d(5, 5, 0.62f, 37199U);
    const PeriodicVoronoiLattice2d dissolutionJoints = buildPeriodicVoronoiLattice2d(11, 11, 0.70f, 38201U);

    evaluatePeriodicSurfaceDetailGrid([&](std::size_t texelIndex, float normalizedX, float normalizedY) {
        const float warpX = samplePeriodicGradientNoise2d(fluteWarp, normalizedX, normalizedY) * 0.022f;
        // Vertical solution-fluted rillenkarren blades (sharp ridges separated by rain-dissolved vertical troughs).
        const float fluteOne =
            1.0f - std::abs(samplePeriodicGradientNoise2d(flutePrimary, normalizedX + warpX, normalizedY));
        const float fluteTwo =
            1.0f - std::abs(samplePeriodicGradientNoise2d(fluteSecondary, normalizedX + warpX * 1.4f, normalizedY));
        const float rillenkarrenRibs = fluteOne * fluteOne * 0.65f + fluteTwo * fluteTwo * 0.35f;

        // Wavy jagged horizontal stylolite dissolution seams.
        const float styloliteCoordinate =
            normalizedY * 6.0f + samplePeriodicGradientNoise2d(styloliteMacro, normalizedX, normalizedY) * 0.28f +
            samplePeriodicGradientNoise2d(styloliteTeeth, normalizedX, normalizedY) * 0.13f;
        const float styloliteFraction = styloliteCoordinate - std::floor(styloliteCoordinate);
        const float styloliteDistance = std::abs(styloliteFraction - 0.5f);
        const float styloliteSeam = 1.0f - smoothstepRange(0.014f, 0.072f, styloliteDistance);

        const PeriodicDetailVoronoiSample block =
            samplePeriodicVoronoi2d(karstBlocks, normalizedX + warpX * 0.8f + 0.31f, normalizedY + 0.57f);
        const PeriodicDetailVoronoiSample joint =
            samplePeriodicVoronoi2d(dissolutionJoints, normalizedX + 0.67f, normalizedY + 0.19f);
        const float blockFractureCut = 1.0f - smoothstepRange(0.015f, 0.075f, block.edgeDistance);
        const float fineJointCut = 1.0f - smoothstepRange(0.008f, 0.045f, joint.edgeDistance);
        const float finePitting = samplePeriodicGradientNoise2d(limestoneGrain, normalizedX, normalizedY);

        const float heightSample = 0.36f + (block.facetElevation - 0.5f) * 0.22f + rillenkarrenRibs * 0.48f +
                                   finePitting * 0.035f - styloliteSeam * 0.38f - blockFractureCut * 0.46f -
                                   fineJointCut * 0.18f;

        const float ribCrestWear = smoothstepRange(0.58f, 0.90f, rillenkarrenRibs);
        const float blockEdgeWear = smoothstepRange(0.045f, 0.095f, block.edgeDistance) *
                                    (1.0f - smoothstepRange(0.095f, 0.17f, block.edgeDistance));

        const float albedoSample = 0.50f + (block.mineralTone - 0.5f) * 0.12f + ribCrestWear * 0.18f +
                                   blockEdgeWear * 0.10f + finePitting * 0.04f - styloliteSeam * 0.26f -
                                   blockFractureCut * 0.24f - fineJointCut * 0.10f;
        const float roughnessSample = 0.46f - (1.0f - ribCrestWear) * 0.08f + ribCrestWear * 0.08f +
                                      styloliteSeam * 0.20f + blockFractureCut * 0.18f + finePitting * 0.06f;

        field.heightValues[texelIndex] = heightSample;
        field.albedoModulationValues[texelIndex] = std::clamp(albedoSample, 0.10f, 0.92f);
        field.roughnessOffsetValues[texelIndex] = std::clamp(roughnessSample, 0.14f, 0.90f);
        field.extraEdgeWearValues[texelIndex] = std::clamp(ribCrestWear * 0.65f + blockEdgeWear * 0.55f, 0.0f, 1.0f);
        field.extraCreviceOcclusionValues[texelIndex] =
            std::clamp(1.0f - styloliteSeam * 0.65f - blockFractureCut * 0.72f - fineJointCut * 0.30f, 0.20f, 1.0f);
    });
    return field;
}

} // namespace derivean::render::world
