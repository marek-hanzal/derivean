#include "surface-detail-textures/fn/GenerateSedimentaryDetailLayers.hpp"

#include "surface-detail-textures/constant/SurfaceDetailTextureConstants.hpp"
#include "surface-detail-textures/fn/SamplePeriodicDetailNoise.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>

namespace derivean::render::world {
namespace {

struct SedimentaryBedAttributes {
    float topBoundary = 1.0f;
    float thickness = 0.1f;
    float protrusionElevation = 0.6f;
    float hardness = 0.6f;
    float mineralTone = 0.5f;
    float crossBedSlant = 1.0f;
    float jointPhaseShift = 0.0f;
};

[[nodiscard]] std::array<SedimentaryBedAttributes, 11U> buildIrregularStrataSequence() noexcept {
    // Alternating thick competent sandstone ledges (18-30 cm) and thin fissile ripple-bedded shale beds (3-6 cm).
    constexpr std::array<float, 11U> bedThicknesses{0.195f, 0.040f, 0.035f, 0.145f, 0.045f, 0.032f,
                                                    0.215f, 0.038f, 0.055f, 0.155f, 0.045f};
    constexpr std::array<float, 11U> bedProtrusions{0.84f, 0.34f, 0.48f, 0.68f, 0.26f, 0.42f,
                                                    0.94f, 0.30f, 0.52f, 0.76f, 0.28f};
    std::array<SedimentaryBedAttributes, 11U> sequence{};
    float cumulativeTop = 0.0f;
    for (std::size_t bedIndex = 0U; bedIndex < bedThicknesses.size(); ++bedIndex) {
        const std::uint32_t bedKey = static_cast<std::uint32_t>(bedIndex) * 977U + 27191U;
        const float thickness = bedThicknesses[bedIndex];
        cumulativeTop += thickness;
        const bool isCompetentLedge = thickness >= 0.10f;
        sequence[bedIndex] = SedimentaryBedAttributes{
            bedIndex + 1U == bedThicknesses.size() ? 1.0f : cumulativeTop,
            thickness,
            bedProtrusions[bedIndex],
            isCompetentLedge ? (0.72f + 0.28f * hashSurfaceDetailUnitFloat(bedKey + 3U))
                             : (0.24f + 0.24f * hashSurfaceDetailUnitFloat(bedKey + 3U)),
            hashSurfaceDetailUnitFloat(bedKey + 31U),
            (bedIndex % 2U == 0U) ? 1.0f : -1.0f,
            hashSurfaceDetailUnitFloat(bedKey + 17U),
        };
    }
    return sequence;
}

} // namespace

SurfaceDetailHeightField generateStratifiedSandstoneDetailField() {
    SurfaceDetailHeightField field = allocateSurfaceDetailHeightField(8.2f, 12.0f, 7.8f);

    const PeriodicGradientLattice2d beddingWarpLow = buildPeriodicGradientLattice2d(3, 2, 21107U);
    const PeriodicGradientLattice2d beddingWarpMedium = buildPeriodicGradientLattice2d(7, 4, 22111U);
    const PeriodicGradientLattice2d beddingWarpFine = buildPeriodicGradientLattice2d(15, 8, 22619U);
    const PeriodicGradientLattice2d cliffSpallLow = buildPeriodicGradientLattice2d(6, 3, 22901U);
    const PeriodicGradientLattice2d cliffSpallMiddle = buildPeriodicGradientLattice2d(13, 7, 23017U);
    const PeriodicGradientLattice2d cliffSpallHigh = buildPeriodicGradientLattice2d(27, 15, 23081U);
    const PeriodicGradientLattice2d laminaDetailLow = buildPeriodicGradientLattice2d(6, 28, 23117U);
    const PeriodicGradientLattice2d laminaDetailHigh = buildPeriodicGradientLattice2d(14, 56, 23629U);
    const PeriodicGradientLattice2d verticalJointField = buildPeriodicGradientLattice2d(6, 2, 24019U);
    const PeriodicGradientLattice2d verticalJointGate = buildPeriodicGradientLattice2d(3, 3, 24083U);
    const PeriodicGradientLattice2d sandGrainCoarse = buildPeriodicGradientLattice2d(64, 64, 24121U);
    const PeriodicGradientLattice2d sandGrainFine = buildPeriodicGradientLattice2d(128, 128, 25127U);

    const auto strataSequence = buildIrregularStrataSequence();
    constexpr float fullTurnRadians = 2.0f * std::numbers::pi_v<float>;

    evaluatePeriodicSurfaceDetailGrid([&](std::size_t texelIndex, float normalizedX, float normalizedY) {
        const float macroUndulation =
            samplePeriodicGradientNoise2d(beddingWarpLow, normalizedX, normalizedY) * 0.036f +
            samplePeriodicGradientNoise2d(beddingWarpMedium, normalizedX, normalizedY) * 0.014f +
            samplePeriodicGradientNoise2d(beddingWarpFine, normalizedX, normalizedY) * 0.005f;
        const float warpedCoordinateY = normalizedY + 0.37f + macroUndulation;
        const float wrappedCoordinateY = warpedCoordinateY - std::floor(warpedCoordinateY);

        std::size_t activeBedIndex = strataSequence.size() - 1U;
        float bedBottom = 0.0f;
        for (std::size_t candidateIndex = 0U; candidateIndex < strataSequence.size(); ++candidateIndex) {
            if (wrappedCoordinateY < strataSequence[candidateIndex].topBoundary) {
                activeBedIndex = candidateIndex;
                break;
            }
            bedBottom = strataSequence[candidateIndex].topBoundary;
        }
        const SedimentaryBedAttributes& bed = strataSequence[activeBedIndex];
        const float bedFraction = std::clamp((wrappedCoordinateY - bedBottom) / bed.thickness, 0.0f, 1.0f);

        // Rugged weathered sandstone spalling breaks up flat bands into natural uneven rock ledges.
        const float weatheredRockSpall =
            samplePeriodicRidgedNoise2d(normalizedX + macroUndulation * 0.8f, normalizedY + macroUndulation,
                                        cliffSpallLow, cliffSpallMiddle, cliffSpallHigh);

        const float edgeSoftness = std::clamp(0.014f / bed.thickness, 0.07f, 0.28f);
        const float lowerUndercut = 1.0f - smoothstepRange(0.0f, edgeSoftness * 1.15f, bedFraction);
        const float upperRollOff = smoothstepRange(1.0f - edgeSoftness * 0.90f, 1.0f, bedFraction);
        const float partingRecess = std::max(lowerUndercut, upperRollOff * 0.72f);
        const float ledgeBody = smoothstepRange(edgeSoftness * 0.25f, edgeSoftness * 1.35f, bedFraction) *
                                (1.0f - smoothstepRange(1.0f - edgeSoftness * 1.10f, 1.0f, bedFraction));
        const float overhangCrest = smoothstepRange(edgeSoftness * 0.65f, edgeSoftness * 1.45f, bedFraction) *
                                    (1.0f - smoothstepRange(edgeSoftness * 1.45f, edgeSoftness * 3.10f, bedFraction));

        // Gentle cross-bedding undulation and papery horizontal shale laminae.
        const float crossPhase = normalizedY * 24.0f + normalizedX * 3.0f * bed.crossBedSlant + macroUndulation * 16.0f;
        const float fineLaminae =
            std::sin(fullTurnRadians * crossPhase) * 0.042f * bed.hardness +
            samplePeriodicGradientNoise2d(laminaDetailLow, normalizedX, normalizedY + macroUndulation) * 0.068f +
            samplePeriodicGradientNoise2d(laminaDetailHigh, normalizedX, normalizedY + macroUndulation) * 0.032f;

        // Rare thin vertical stress joints gated by a low-frequency mask and confined to competent sandstone ledges.
        const float jointZoneSignal =
            0.5f + 0.5f * samplePeriodicGradientNoise2d(verticalJointGate, normalizedX, normalizedY);
        const float jointZoneMask =
            smoothstepRange(0.60f, 0.82f, jointZoneSignal) * smoothstepRange(0.56f, 0.78f, bed.hardness);
        const float jointNoise = samplePeriodicGradientNoise2d(
            verticalJointField, normalizedX + bed.jointPhaseShift + macroUndulation * 0.6f, normalizedY);
        const float thinVerticalJoint =
            (1.0f - smoothstepRange(0.004f, 0.034f, std::abs(jointNoise))) * ledgeBody * jointZoneMask;

        const float sandGrain = samplePeriodicGradientNoise2d(sandGrainCoarse, normalizedX, normalizedY) * 0.60f +
                                samplePeriodicGradientNoise2d(sandGrainFine, normalizedX, normalizedY) * 0.40f;

        const float differentialElevation =
            0.08f + bed.protrusionElevation * (0.48f + 0.34f * weatheredRockSpall) * (0.42f + 0.58f * ledgeBody);
        const float heightSample = differentialElevation + fineLaminae * (0.45f + 0.55f * ledgeBody) +
                                   sandGrain * 0.032f - partingRecess * 0.14f - thinVerticalJoint * 0.22f;

        const float albedoSample = 0.50f + (bed.mineralTone - 0.5f) * 0.20f + (weatheredRockSpall - 0.5f) * 0.12f +
                                   fineLaminae * 0.80f + overhangCrest * 0.06f + sandGrain * 0.048f -
                                   partingRecess * 0.10f - thinVerticalJoint * 0.10f;
        const float roughnessSample =
            0.54f + sandGrain * 0.13f - overhangCrest * 0.09f + partingRecess * 0.10f + thinVerticalJoint * 0.10f;

        field.heightValues[texelIndex] = heightSample;
        field.albedoModulationValues[texelIndex] = std::clamp(albedoSample, 0.22f, 0.78f);
        field.roughnessOffsetValues[texelIndex] = std::clamp(roughnessSample, 0.24f, 0.84f);
        field.extraEdgeWearValues[texelIndex] = std::clamp(
            overhangCrest * (0.45f + 0.40f * bed.hardness) + smoothstepRange(0.72f, 0.94f, weatheredRockSpall) * 0.35f,
            0.0f, 1.0f);
        field.extraCreviceOcclusionValues[texelIndex] =
            std::clamp(1.0f - partingRecess * 0.20f - thinVerticalJoint * 0.28f, 0.72f, 1.0f);
    });
    return field;
}

SurfaceDetailHeightField generateKarstLimestoneDetailField() {
    SurfaceDetailHeightField field = allocateSurfaceDetailHeightField(8.2f, 11.5f, 8.0f);

    // Weathered broad pale limestone slabs with sculptural vertical rain-dissolution rillenkarren flutes.
    const PeriodicGradientLattice2d slabLow = buildPeriodicGradientLattice2d(3, 2, 30103U);
    const PeriodicGradientLattice2d slabMiddle = buildPeriodicGradientLattice2d(7, 5, 30631U);
    const PeriodicGradientLattice2d slabHigh = buildPeriodicGradientLattice2d(15, 11, 31019U);
    const PeriodicGradientLattice2d fluteWarpLow = buildPeriodicGradientLattice2d(4, 2, 31121U);
    const PeriodicGradientLattice2d fluteWarpHigh = buildPeriodicGradientLattice2d(10, 4, 31643U);
    const PeriodicGradientLattice2d flutePrimary = buildPeriodicGradientLattice2d(11, 2, 32141U);
    const PeriodicGradientLattice2d fluteSecondary = buildPeriodicGradientLattice2d(23, 5, 33151U);
    const PeriodicGradientLattice2d fluteTertiary = buildPeriodicGradientLattice2d(46, 10, 33391U);
    const PeriodicGradientLattice2d fluteZoneMask = buildPeriodicGradientLattice2d(3, 3, 33647U);

    // Subtle irregular wavy horizontal stylolite sutures and chalky solution micro-pits.
    const PeriodicGradientLattice2d styloliteMacro = buildPeriodicGradientLattice2d(4, 3, 34157U);
    const PeriodicGradientLattice2d styloliteTeeth = buildPeriodicGradientLattice2d(26, 6, 35171U);
    const PeriodicGradientLattice2d limestoneGrain = buildPeriodicGradientLattice2d(64, 64, 36187U);
    const PeriodicGradientLattice2d chalkMicroPits = buildPeriodicGradientLattice2d(128, 128, 37199U);

    evaluatePeriodicSurfaceDetailGrid([&](std::size_t texelIndex, float normalizedX, float normalizedY) {
        const float warpX = samplePeriodicGradientNoise2d(fluteWarpLow, normalizedX, normalizedY) * 0.036f +
                            samplePeriodicGradientNoise2d(fluteWarpHigh, normalizedX, normalizedY) * 0.012f;
        const float slabUndulation =
            samplePeriodicFractalNoise2d(normalizedX + warpX * 0.7f, normalizedY, slabLow, slabMiddle, slabHigh);

        // Soft vertical rain-dissolved rillenkarren flutes with smooth sunlit ribs and concave runoff runnels.
        const float fluteClusterWeight =
            0.40f + 0.60f * smoothstepRange(-0.22f, 0.55f,
                                            samplePeriodicGradientNoise2d(fluteZoneMask, normalizedX, normalizedY));
        const float rawFluteOne = samplePeriodicGradientNoise2d(flutePrimary, normalizedX + warpX, normalizedY);
        const float rawFluteTwo =
            samplePeriodicGradientNoise2d(fluteSecondary, normalizedX + warpX * 1.35f, normalizedY);
        const float rawFluteThree =
            samplePeriodicGradientNoise2d(fluteTertiary, normalizedX + warpX * 1.6f, normalizedY);
        const float bladeOne = 1.0f - std::abs(rawFluteOne);
        const float bladeTwo = 1.0f - std::abs(rawFluteTwo);
        const float bladeThree = 1.0f - std::abs(rawFluteThree);
        const float rillenkarrenFlutes =
            (bladeOne * bladeOne * 0.48f + bladeTwo * bladeTwo * 0.34f + bladeThree * bladeThree * 0.18f) *
            fluteClusterWeight;

        // Subtle wavy horizontal stylolite seams integrated into limestone bedding steps, interrupted by runoff flutes.
        const float styloliteCoordinate =
            normalizedY * 3.0f + samplePeriodicGradientNoise2d(styloliteMacro, normalizedX, normalizedY) * 0.38f +
            samplePeriodicGradientNoise2d(styloliteTeeth, normalizedX, normalizedY) * 0.10f;
        const float styloliteFraction = styloliteCoordinate - std::floor(styloliteCoordinate);
        const float beddingStep = smoothstepRange(0.42f, 0.58f, styloliteFraction) * 0.14f;
        const float styloliteDistance = std::abs(styloliteFraction - 0.5f);
        const float styloliteFade =
            (0.28f + 0.72f * smoothstepRange(-0.30f, 0.45f, slabUndulation)) * (1.0f - 0.45f * rillenkarrenFlutes);
        const float styloliteSeam = (1.0f - smoothstepRange(0.006f, 0.032f, styloliteDistance)) * styloliteFade;

        const float chalkGrain = samplePeriodicGradientNoise2d(limestoneGrain, normalizedX, normalizedY);
        const float fineNoise = samplePeriodicGradientNoise2d(chalkMicroPits, normalizedX, normalizedY);
        const float chalkMicroPit = smoothstepRange(0.54f, 0.88f, -chalkGrain * 0.52f - fineNoise * 0.48f);

        const float heightSample = 0.24f + slabUndulation * 0.24f + beddingStep + rillenkarrenFlutes * 0.52f +
                                   chalkGrain * 0.028f + fineNoise * 0.014f - styloliteSeam * 0.16f -
                                   chalkMicroPit * 0.095f;

        const float fluteCrestWear = smoothstepRange(0.52f, 0.86f, rillenkarrenFlutes);
        const float albedoSample = 0.50f + slabUndulation * 0.10f + fluteCrestWear * 0.12f + chalkGrain * 0.036f -
                                   styloliteSeam * 0.10f - chalkMicroPit * 0.09f;
        const float roughnessSample = 0.48f - (1.0f - fluteCrestWear) * 0.08f + fluteCrestWear * 0.06f +
                                      styloliteSeam * 0.10f + chalkMicroPit * 0.16f + chalkGrain * 0.06f;

        field.heightValues[texelIndex] = heightSample;
        field.albedoModulationValues[texelIndex] = std::clamp(albedoSample, 0.24f, 0.76f);
        field.roughnessOffsetValues[texelIndex] = std::clamp(roughnessSample, 0.24f, 0.82f);
        field.extraEdgeWearValues[texelIndex] = std::clamp(fluteCrestWear * 0.68f, 0.0f, 1.0f);
        field.extraCreviceOcclusionValues[texelIndex] =
            std::clamp(1.0f - styloliteSeam * 0.24f - chalkMicroPit * 0.18f, 0.72f, 1.0f);
    });
    return field;
}

} // namespace derivean::render::world
