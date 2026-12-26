#include "surface-detail-textures/fn/GenerateIgneousDetailLayers.hpp"

#include "surface-detail-textures/constant/SurfaceDetailTextureConstants.hpp"
#include "surface-detail-textures/fn/SamplePeriodicDetailNoise.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>

namespace derivean::render::world {
namespace {

struct BasaltColumnAttributes {
    float rightBoundary = 1.0f;
    float width = 0.1f;
    float baseElevation = 0.5f;
    float planarTilt = 0.0f;
    float mineralTone = 0.5f;
    float crossBreakShift = 0.0f;
};

// Soft terraced step profile turns smooth ridged slopes into crisp fractured crystalline rock benches.
[[nodiscard]] float evaluateSteppedRockBench(float inputSignal, float stepCount) noexcept {
    const float scaled = inputSignal * stepCount;
    const float wholeStep = std::floor(scaled);
    const float localFraction = scaled - wholeStep;
    const float softenedFraction = smoothstepRange(0.18f, 0.88f, localFraction);
    return (wholeStep + localFraction * 0.42f + softenedFraction * 0.58f) / stepCount;
}

[[nodiscard]] std::array<BasaltColumnAttributes, 7U> buildVerticalBasaltColumnSequence() noexcept {
    // Seven bold irregular vertical basalt prism faces (~16-24 cm fine, ~0.9-1.3 m macro) with 3:1 to 4:1 vertical
    // aspect.
    constexpr std::array<float, 7U> columnWidths{0.155f, 0.125f, 0.170f, 0.130f, 0.145f, 0.120f, 0.155f};
    constexpr std::array<float, 7U> columnElevations{0.82f, 0.38f, 0.90f, 0.50f, 0.74f, 0.34f, 0.66f};
    std::array<BasaltColumnAttributes, 7U> columns{};
    float cumulativeRight = 0.0f;
    for (std::size_t columnIndex = 0U; columnIndex < columnWidths.size(); ++columnIndex) {
        const std::uint32_t columnKey = static_cast<std::uint32_t>(columnIndex) * 1319U + 18143U;
        const float width = columnWidths[columnIndex];
        cumulativeRight += width;
        const float tiltSign = (columnIndex % 2U == 0U) ? 1.0f : -1.0f;
        columns[columnIndex] = BasaltColumnAttributes{
            columnIndex + 1U == columnWidths.size() ? 1.0f : cumulativeRight,
            width,
            columnElevations[columnIndex],
            tiltSign * (0.18f + 0.16f * hashSurfaceDetailUnitFloat(columnKey + 7U)),
            hashSurfaceDetailUnitFloat(columnKey + 29U),
            hashSurfaceDetailUnitFloat(columnKey + 53U),
        };
    }
    return columns;
}

} // namespace

SurfaceDetailHeightField generateGraniteGneissDetailField() {
    SurfaceDetailHeightField field = allocateSurfaceDetailHeightField(8.8f, 14.0f, 8.2f);

    const PeriodicGradientLattice2d coarseWarpX = buildPeriodicGradientLattice2d(3, 3, 1013U);
    const PeriodicGradientLattice2d coarseWarpY = buildPeriodicGradientLattice2d(3, 3, 2027U);
    const PeriodicGradientLattice2d mediumWarpX = buildPeriodicGradientLattice2d(9, 9, 3041U);
    const PeriodicGradientLattice2d mediumWarpY = buildPeriodicGradientLattice2d(9, 9, 4057U);

    // Anisotropic multi-octave ridged crystalline rock slabs, stepped fracture benches, and craggy micro-relief.
    const PeriodicGradientLattice2d slabRidgeLow = buildPeriodicGradientLattice2d(4, 3, 5077U);
    const PeriodicGradientLattice2d slabRidgeMiddle = buildPeriodicGradientLattice2d(9, 6, 6089U);
    const PeriodicGradientLattice2d slabRidgeHigh = buildPeriodicGradientLattice2d(19, 13, 7103U);
    const PeriodicGradientLattice2d fractureRidgeLow = buildPeriodicGradientLattice2d(7, 11, 8117U);
    const PeriodicGradientLattice2d fractureRidgeMiddle = buildPeriodicGradientLattice2d(15, 23, 9133U);
    const PeriodicGradientLattice2d fractureRidgeHigh = buildPeriodicGradientLattice2d(31, 47, 10151U);

    // Low-frequency fracture-zone mask (> 0.58) gates clustered organic hairline cracks so bedrock never forms a grid.
    const PeriodicGradientLattice2d fractureZoneLow = buildPeriodicGradientLattice2d(3, 3, 11171U);
    const PeriodicGradientLattice2d fractureZoneMiddle = buildPeriodicGradientLattice2d(6, 6, 11239U);
    const PeriodicGradientLattice2d fractureZoneHigh = buildPeriodicGradientLattice2d(12, 12, 11311U);
    const PeriodicVoronoiLattice2d sparseFractureNetwork = buildPeriodicVoronoiLattice2d(6, 5, 0.94f, 11411U);

    const PeriodicGradientLattice2d mineralSpeckleCoarse = buildPeriodicGradientLattice2d(52, 52, 11519U);
    const PeriodicGradientLattice2d mineralSpeckleMicro = buildPeriodicGradientLattice2d(118, 118, 11621U);

    constexpr float fullTurnRadians = 2.0f * std::numbers::pi_v<float>;

    evaluatePeriodicSurfaceDetailGrid([&](std::size_t texelIndex, float normalizedX, float normalizedY) {
        const float warpOffsetX = samplePeriodicGradientNoise2d(coarseWarpX, normalizedX, normalizedY) * 0.068f +
                                  samplePeriodicGradientNoise2d(mediumWarpX, normalizedX, normalizedY) * 0.022f;
        const float warpOffsetY = samplePeriodicGradientNoise2d(coarseWarpY, normalizedX, normalizedY) * 0.068f +
                                  samplePeriodicGradientNoise2d(mediumWarpY, normalizedX, normalizedY) * 0.022f;
        const float warpedX = normalizedX + warpOffsetX;
        const float warpedY = normalizedY + warpOffsetY;

        const float broadRockFaces =
            samplePeriodicRidgedNoise2d(warpedX, warpedY, slabRidgeLow, slabRidgeMiddle, slabRidgeHigh);
        const float steppedRockSlabs = evaluateSteppedRockBench(broadRockFaces, 3.5f);
        const float angularCrags = samplePeriodicRidgedNoise2d(
            normalizedX + warpOffsetX * 0.72f + 0.31f, normalizedY + warpOffsetY * 0.72f + 0.19f, fractureRidgeLow,
            fractureRidgeMiddle, fractureRidgeHigh);

        const float foliationPhase = normalizedY * 5.0f + normalizedX * 1.0f + warpOffsetX * 5.5f + warpOffsetY * 2.4f;
        const float gneissCleavageSheet = std::sin(fullTurnRadians * foliationPhase) * 0.065f;

        const float rawZoneNoise = samplePeriodicFractalNoise2d(normalizedX, normalizedY, fractureZoneLow,
                                                                fractureZoneMiddle, fractureZoneHigh);
        const float fractureZoneSignal = std::clamp(0.50f + rawZoneNoise * 0.85f, 0.0f, 1.0f);
        const float fractureZoneMask = smoothstepRange(0.58f, 0.80f, fractureZoneSignal);
        float hairlineFractureCut = 0.0f;
        float fractureStepOffset = 0.0f;
        float fractureEdgeLip = 0.0f;
        if (fractureZoneMask > 0.001f) {
            const PeriodicDetailVoronoiSample fractureSample =
                samplePeriodicVoronoi2d(sparseFractureNetwork, normalizedX + warpOffsetX * 1.25f + 0.17f,
                                        normalizedY + warpOffsetY * 1.25f + 0.43f);
            hairlineFractureCut =
                (1.0f - smoothstepRange(0.003f, 0.028f, fractureSample.edgeDistance)) * fractureZoneMask;
            fractureStepOffset = (fractureSample.facetElevation - 0.5f) * 0.14f * fractureZoneMask;
            fractureEdgeLip = smoothstepRange(0.016f, 0.045f, fractureSample.edgeDistance) *
                              (1.0f - smoothstepRange(0.045f, 0.095f, fractureSample.edgeDistance)) * fractureZoneMask;
        }

        // Crisp crystalline salt-and-pepper mineral speckle (quartz, feldspar, biotite mica).
        const float coarseMineral = samplePeriodicGradientNoise2d(mineralSpeckleCoarse, normalizedX, normalizedY);
        const float microMineral = samplePeriodicGradientNoise2d(mineralSpeckleMicro, normalizedX, normalizedY);
        const float quartzSparkle = smoothstepRange(0.22f, 0.66f, coarseMineral * 0.46f + microMineral * 0.54f);
        const float biotiteFleck = smoothstepRange(0.24f, 0.66f, -coarseMineral * 0.52f - microMineral * 0.48f);

        const float heightSample = 0.14f + steppedRockSlabs * 0.48f + angularCrags * 0.32f + gneissCleavageSheet +
                                   fractureStepOffset + coarseMineral * 0.030f + microMineral * 0.020f -
                                   hairlineFractureCut * 0.30f;

        const float ridgeCrestWear = smoothstepRange(0.68f, 0.92f, broadRockFaces * 0.58f + angularCrags * 0.42f);
        const float albedoSample = 0.50f + (steppedRockSlabs - 0.5f) * 0.14f + gneissCleavageSheet * 0.65f +
                                   quartzSparkle * 0.24f - biotiteFleck * 0.22f + ridgeCrestWear * 0.06f -
                                   hairlineFractureCut * 0.14f;
        const float roughnessSample = 0.50f - quartzSparkle * 0.12f + biotiteFleck * 0.08f +
                                      (1.0f - angularCrags) * 0.09f + hairlineFractureCut * 0.14f;

        field.heightValues[texelIndex] = heightSample;
        field.albedoModulationValues[texelIndex] = std::clamp(albedoSample, 0.18f, 0.82f);
        field.roughnessOffsetValues[texelIndex] = std::clamp(roughnessSample, 0.22f, 0.82f);
        field.extraEdgeWearValues[texelIndex] =
            std::clamp(fractureEdgeLip * 0.65f + ridgeCrestWear * 0.52f, 0.0f, 1.0f);
        field.extraCreviceOcclusionValues[texelIndex] = std::clamp(1.0f - hairlineFractureCut * 0.28f, 0.70f, 1.0f);
    });
    return field;
}

SurfaceDetailHeightField generateColumnarBasaltDetailField() {
    SurfaceDetailHeightField field = allocateSurfaceDetailHeightField(8.8f, 13.0f, 8.5f);

    // Tall fractured vertical basalt prism slabs (aspect 3:1-4:1 along cliff vertical axis normalizedY).
    const PeriodicGradientLattice2d verticalJointWarpLow = buildPeriodicGradientLattice2d(3, 2, 12101U);
    const PeriodicGradientLattice2d verticalJointWarpMedium = buildPeriodicGradientLattice2d(9, 5, 13109U);
    const PeriodicGradientLattice2d verticalJointWarpFine = buildPeriodicGradientLattice2d(21, 11, 13381U);
    const PeriodicGradientLattice2d crossFractureWarp = buildPeriodicGradientLattice2d(4, 3, 13619U);
    const PeriodicGradientLattice2d crossFractureGate = buildPeriodicGradientLattice2d(3, 4, 13883U);
    const PeriodicGradientLattice2d conchoidalLow = buildPeriodicGradientLattice2d(7, 4, 14107U);
    const PeriodicGradientLattice2d conchoidalMiddle = buildPeriodicGradientLattice2d(16, 10, 15121U);
    const PeriodicGradientLattice2d conchoidalHigh = buildPeriodicGradientLattice2d(34, 22, 16127U);
    const PeriodicGradientLattice2d angularShatterLow = buildPeriodicGradientLattice2d(11, 17, 16411U);
    const PeriodicGradientLattice2d angularShatterHigh = buildPeriodicGradientLattice2d(23, 37, 16651U);
    const PeriodicGradientLattice2d vesicleCoarse = buildPeriodicGradientLattice2d(48, 48, 17137U);
    const PeriodicGradientLattice2d vesicleFine = buildPeriodicGradientLattice2d(96, 96, 17659U);

    const auto basaltColumns = buildVerticalBasaltColumnSequence();

    evaluatePeriodicSurfaceDetailGrid([&](std::size_t texelIndex, float normalizedX, float normalizedY) {
        const float warpX = samplePeriodicFractalNoise2d(normalizedX, normalizedY, verticalJointWarpLow,
                                                         verticalJointWarpMedium, verticalJointWarpFine) *
                            0.048f;
        const float warpY = samplePeriodicGradientNoise2d(crossFractureWarp, normalizedX, normalizedY) * 0.070f;
        const float shiftedX = normalizedX + 0.23f + warpX;
        const float wrappedX = shiftedX - std::floor(shiftedX);

        std::size_t activeColumnIndex = basaltColumns.size() - 1U;
        float columnLeft = 0.0f;
        for (std::size_t candidateIndex = 0U; candidateIndex < basaltColumns.size(); ++candidateIndex) {
            if (wrappedX < basaltColumns[candidateIndex].rightBoundary) {
                activeColumnIndex = candidateIndex;
                break;
            }
            columnLeft = basaltColumns[candidateIndex].rightBoundary;
        }
        const BasaltColumnAttributes& column = basaltColumns[activeColumnIndex];
        const float columnFraction = std::clamp((wrappedX - columnLeft) / column.width, 0.0f, 1.0f);
        const float columnEdgeDistance = std::min(columnFraction, 1.0f - columnFraction);
        const float edgeMargin = std::clamp(0.010f / column.width, 0.06f, 0.12f);
        const float columnFaceBody = smoothstepRange(0.0f, edgeMargin, columnEdgeDistance);
        const float gateNoise = samplePeriodicGradientNoise2d(crossFractureGate, normalizedX, normalizedY);
        const float verticalJointGroove =
            (1.0f - columnFaceBody) * (0.35f + 0.65f * smoothstepRange(-0.35f, 0.55f, gateNoise));
        const float columnShoulderWear =
            smoothstepRange(edgeMargin * 0.5f, edgeMargin * 1.4f, columnEdgeDistance) *
            (1.0f - smoothstepRange(edgeMargin * 1.4f, edgeMargin * 3.0f, columnEdgeDistance));

        // Sparse jagged horizontal fracture steps gated by low-frequency shatter zones (never a regular brick grid).
        const float segmentCoordinate = (normalizedY + column.crossBreakShift + warpY) * 2.0f;
        const int segmentIndex = ((static_cast<int>(std::floor(segmentCoordinate)) % 2) + 2) % 2;
        const float segmentFraction = segmentCoordinate - std::floor(segmentCoordinate);
        const float segmentEdgeDistance = std::min(segmentFraction, 1.0f - segmentFraction);
        const float crossBreakGate = smoothstepRange(
            0.18f, 0.68f, samplePeriodicGradientNoise2d(crossFractureGate, normalizedX + 0.41f, normalizedY + 0.17f));
        const std::uint32_t segmentKey =
            static_cast<std::uint32_t>(activeColumnIndex * 19U + segmentIndex * 7U + 19001U);
        const float segmentStep = (hashSurfaceDetailUnitFloat(segmentKey) - 0.5f) * 0.22f *
                                  smoothstepRange(0.04f, 0.18f, segmentEdgeDistance);
        const float crossBreakGroove =
            (1.0f - smoothstepRange(0.0f, 0.045f, segmentEdgeDistance)) * columnFaceBody * crossBreakGate;

        // Bold angular conchoidal volcanic spalling, oblique shatter ridges, and subtle dark micro-vesicular pitting.
        const float warpedX = normalizedX + warpX;
        const float conchoidalSpalling =
            samplePeriodicRidgedNoise2d(warpedX + column.planarTilt * 0.14f, normalizedY + warpY * 0.6f, conchoidalLow,
                                        conchoidalMiddle, conchoidalHigh);
        const float shatterLow =
            1.0f - std::abs(samplePeriodicGradientNoise2d(angularShatterLow, warpedX, normalizedY));
        const float shatterHigh =
            1.0f - std::abs(samplePeriodicGradientNoise2d(angularShatterHigh, warpedX, normalizedY));
        const float shatterFacets = shatterLow * 0.55f + shatterHigh * 0.45f;
        const float coarseVesicle = samplePeriodicGradientNoise2d(vesicleCoarse, normalizedX, normalizedY);
        const float fineVesicle = samplePeriodicGradientNoise2d(vesicleFine, normalizedX, normalizedY);
        const float vesiclePin = smoothstepRange(0.56f, 0.88f, -coarseVesicle * 0.55f - fineVesicle * 0.45f);

        const float tiltedColumnFace =
            (column.baseElevation + segmentStep + (columnFraction - 0.5f) * column.planarTilt) *
            (0.62f + 0.38f * columnFaceBody);
        const float spallCrestWear = smoothstepRange(0.64f, 0.90f, conchoidalSpalling * 0.7f + shatterFacets * 0.3f);
        field.heightValues[texelIndex] = 0.08f + tiltedColumnFace * 0.48f + conchoidalSpalling * 0.34f +
                                         shatterFacets * 0.18f + fineVesicle * 0.018f - verticalJointGroove * 0.14f -
                                         crossBreakGroove * 0.16f - vesiclePin * 0.13f;
        field.albedoModulationValues[texelIndex] =
            std::clamp(0.50f + (column.mineralTone - 0.5f) * 0.15f + (conchoidalSpalling - 0.5f) * 0.16f +
                           columnShoulderWear * 0.06f + fineVesicle * 0.030f - verticalJointGroove * 0.07f -
                           crossBreakGroove * 0.08f - vesiclePin * 0.16f,
                       0.20f, 0.80f);
        field.roughnessOffsetValues[texelIndex] =
            std::clamp(0.46f - conchoidalSpalling * 0.12f + columnShoulderWear * 0.08f + verticalJointGroove * 0.09f +
                           crossBreakGroove * 0.09f + vesiclePin * 0.19f + fineVesicle * 0.04f,
                       0.22f, 0.84f);
        field.extraEdgeWearValues[texelIndex] =
            std::clamp(columnShoulderWear * 0.54f + spallCrestWear * 0.56f, 0.0f, 1.0f);
        field.extraCreviceOcclusionValues[texelIndex] =
            std::clamp(1.0f - verticalJointGroove * 0.16f - crossBreakGroove * 0.20f - vesiclePin * 0.24f, 0.70f, 1.0f);
    });
    return field;
}

} // namespace derivean::render::world
