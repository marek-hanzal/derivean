#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalMoltenCrustVoronoiField.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::engine::terrainArchetypes::detail {

// Multi-scale convective boundary-layer domain regimes (168 m - 672 m upwelling pools vs. cool downwelling shield
// compression belts) and 3-tier rigid tilted crustal slabs (63 m mature shields, 28 m rafting plates, 10.5 m
// foundering fragments) mirrored bit-for-bit in GPU UnifiedArchetypeMagmaHierarchy.slang.
// References: Solomatov (2000); Hon et al. (1994); Flynn et al. (1993); Spampinato et al. (2008); docs/credits.md.
struct MoltenCrustConvectiveRegimeSample {
    double upwellingIntensity = 0.0;
    double upwellingPoolMask = 0.0;
    double compressionIntensity = 0.0;
    double mediumBreakupWeight = 0.0;
    double smallFounderWeight = 0.0;
    core::Vector3Double macroWarpMeters{0.0, 0.0, 0.0};
};

struct MoltenCrustHierarchyPlateSample {
    double slabElevationFactor = 0.0;
    double subductionOverflowMask = 0.0;
    double slabTopElevationMeters = 0.0;
    double recessFloorElevationMeters = 0.0;
    double primaryInsetMeters = 0.0;
    double slabAgeUnit = 0.5;
    double cliffRimBand = 0.0;
    double upwellingIntensity = 0.0;
    double upwellingPoolMask = 0.0;
    double compressionIntensity = 0.0;
};

[[nodiscard]] inline core::Vector3Double offsetWorldPositionMeters(const core::Vector3Double& baseMeters,
                                                                   const core::Vector3Double& offsetMeters,
                                                                   double scale) noexcept {
    return core::Vector3Double{
        baseMeters.coordinateX + scale * offsetMeters.coordinateX,
        baseMeters.coordinateY + scale * offsetMeters.coordinateY,
        baseMeters.coordinateZ + scale * offsetMeters.coordinateZ,
    };
}

[[nodiscard]] inline MoltenCrustConvectiveRegimeSample evaluateMoltenCrustConvectiveRegime(
    const core::Vector3Double& spherePositionMeters, std::uint64_t planetSeed) noexcept {
    const core::Vector3Double megaNoise = evaluateMoltenCrustVectorNoiseThreeDimensional(
        spherePositionMeters, moltenCrustMegaConvectionScaleMeters, planetSeed ^ moltenCrustMegaConvectionSeedSalt);
    const core::Vector3Double warpedMacroPosition = offsetWorldPositionMeters(spherePositionMeters, megaNoise, 38.0);
    const core::Vector3Double macroNoise = evaluateMoltenCrustVectorNoiseThreeDimensional(
        warpedMacroPosition, moltenCrustMacroConvectionScaleMeters, planetSeed ^ moltenCrustMacroConvectionSeedSalt);
    const core::Vector3Double mesoNoise = evaluateMoltenCrustVectorNoiseThreeDimensional(
        warpedMacroPosition, moltenCrustMesoConvectionScaleMeters, planetSeed ^ moltenCrustMesoConvectionSeedSalt);

    const double convectiveDomeSignal =
        0.52 * macroNoise.coordinateX + 0.34 * mesoNoise.coordinateY + 0.14 * megaNoise.coordinateX;
    const double spreadingLeadDistance = std::abs(macroNoise.coordinateZ + 0.42 * mesoNoise.coordinateX);
    const double spreadingLeadBand =
        (1.0 - evaluateHermiteSmoothStep(0.03, 0.21, spreadingLeadDistance)) *
        evaluateHermiteSmoothStep(-0.22, 0.35, macroNoise.coordinateY + 0.35 * megaNoise.coordinateZ);

    const double domeUpwelling = evaluateHermiteSmoothStep(0.14, 0.62, convectiveDomeSignal);
    const double upwellingIntensity = std::clamp(std::max(domeUpwelling, 0.88 * spreadingLeadBand), 0.0, 1.0);
    const double upwellingPoolMask =
        std::clamp(std::max(evaluateHermiteSmoothStep(0.38, 0.72, convectiveDomeSignal),
                            0.90 * evaluateHermiteSmoothStep(0.66, 0.94, spreadingLeadBand)),
                   0.0, 1.0);
    const double compressionIntensity =
        (1.0 - evaluateHermiteSmoothStep(-0.36, 0.16, convectiveDomeSignal)) * (1.0 - 0.85 * spreadingLeadBand);
    return MoltenCrustConvectiveRegimeSample{
        .upwellingIntensity = upwellingIntensity,
        .upwellingPoolMask = upwellingPoolMask,
        .compressionIntensity = compressionIntensity,
        .mediumBreakupWeight = evaluateHermiteSmoothStep(-0.18, 0.22, convectiveDomeSignal + 0.46 * spreadingLeadBand),
        .smallFounderWeight = evaluateHermiteSmoothStep(0.24, 0.62, upwellingIntensity),
        .macroWarpMeters = core::scaleVector(mesoNoise, moltenCrustLargeShieldWarpAmplitudeMeters),
    };
}

[[nodiscard]] inline double evaluateRigidSlabTiltOffsetMeters(const core::Vector3Double& localCellOffsetMeters,
                                                              const core::Vector3Double& radialUpUnit,
                                                              std::uint64_t cellHash, double maximumSlopeTangent,
                                                              double plateRadiusReferenceMeters) noexcept {
    const core::Vector3Double rawTilt =
        convertMoltenHashToSignedTriple(mixSplitMix64Bits(cellHash ^ 0xD1B54A32D192ED03ULL));
    const double radialProjection = core::computeDotProduct(rawTilt, radialUpUnit);
    const core::Vector3Double tangentTilt{
        rawTilt.coordinateX - radialUpUnit.coordinateX * radialProjection,
        rawTilt.coordinateY - radialUpUnit.coordinateY * radialProjection,
        rawTilt.coordinateZ - radialUpUnit.coordinateZ * radialProjection,
    };
    const double tangentLength = core::computeVectorLength(tangentTilt);
    if (!(tangentLength > 1.0e-6)) {
        return 0.0;
    }
    const double tiltMagnitudeUnit =
        0.52 + 0.48 * convertMoltenHashToTop24UnitDouble(mixSplitMix64Bits(cellHash ^ 0x9E3779B97F4A7C15ULL));
    const double signedProjectionMeters =
        std::clamp(core::computeDotProduct(localCellOffsetMeters, tangentTilt) / tangentLength,
                   -plateRadiusReferenceMeters, plateRadiusReferenceMeters);
    return std::clamp(signedProjectionMeters * maximumSlopeTangent * tiltMagnitudeUnit,
                      -moltenCrustMaximumTiltDropMeters, moltenCrustMaximumTiltRiseMeters);
}

[[nodiscard]] inline MoltenCrustHierarchyPlateSample evaluateMoltenCrustHierarchyPlateSample(
    const core::Vector3Double& spherePositionMeters, const core::Vector3Double& radialUpUnit, std::uint64_t planetSeed,
    double riftOpenness, double clampedDetailBudget, const core::Vector3Double& domainWarp,
    const core::Vector3Double& surfaceRoughnessNoise, double horizontalFilterWidthMeters = 0.25) noexcept {
    const double safeFilterWidthMeters = sanitizeNonNegativeDouble(horizontalFilterWidthMeters);
    const double effectiveSlabWallWidthMeters = std::max(moltenCrustSlabWallWidthMeters, 1.5 * safeFilterWidthMeters);
    const double effectiveSecondarySlabWallWidthMeters =
        std::max(moltenCrustSecondarySlabWallWidthMeters, 1.5 * safeFilterWidthMeters);
    const MoltenCrustConvectiveRegimeSample regime =
        evaluateMoltenCrustConvectiveRegime(spherePositionMeters, planetSeed);
    const auto cellUnit = [](std::uint64_t hash, std::uint64_t salt) noexcept {
        return convertMoltenHashToTop24UnitDouble(mixSplitMix64Bits(hash ^ salt));
    };

    const core::Vector3Double shieldQuery =
        offsetWorldPositionMeters(core::addVectors(spherePositionMeters, regime.macroWarpMeters), domainWarp, 1.40);
    const MoltenCrustVoronoiCellHit shieldHit = evaluateMoltenCrustVoronoiCell(
        shieldQuery, moltenCrustLargeShieldScaleMeters, planetSeed ^ moltenCrustLargeShieldSeedSalt);
    const double effectiveMediumBreakup =
        std::clamp(evaluateHermiteSmoothStep(0.16, 0.60,
                                             regime.mediumBreakupWeight +
                                                 0.24 * (cellUnit(shieldHit.cellHash, 0xA24BAED4963EE407ULL) - 0.5)),
                   0.0, 1.0);

    const MoltenCrustVoronoiCellHit raftHit = evaluateMoltenCrustVoronoiCell(
        offsetWorldPositionMeters(spherePositionMeters, domainWarp, moltenCrustDomainWarpAmplitudeMeters),
        moltenCrustRaftPlateScaleMeters, planetSeed ^ moltenCrustPrimarySeedSalt);

    const double riftModulation = 0.78 + 0.44 * (0.5 + 0.5 * surfaceRoughnessNoise.coordinateZ);
    const double regimeRiftMultiplier =
        std::lerp(moltenCrustCompressionRiftScale, 1.38, regime.upwellingIntensity) * riftModulation;
    const double poolErosionMeters = moltenCrustUpwellingPoolErosionMeters * regime.upwellingPoolMask * riftOpenness;

    const double shieldInsetMeters =
        shieldHit.edgeDistanceMeters -
        (moltenCrustPrimaryRiftMaximumHalfWidthMeters * 1.08 * regimeRiftMultiplier * riftOpenness + poolErosionMeters);
    const double shieldSlabFactor =
        evaluateHermiteSmoothStep(0.0, effectiveSlabWallWidthMeters * 1.25, shieldInsetMeters);

    const double raftInsetMeters =
        raftHit.edgeDistanceMeters -
        (moltenCrustPrimaryRiftMaximumHalfWidthMeters * regimeRiftMultiplier * riftOpenness + 0.80 * poolErosionMeters);
    const double carvedMediumSlabFactor =
        1.0 -
        effectiveMediumBreakup * (1.0 - evaluateHermiteSmoothStep(0.0, effectiveSlabWallWidthMeters, raftInsetMeters));

    double founderSlabFactor = 1.0;
    double founderTiltMeters = 0.0;
    double founderBuoyancyUnit = 0.0;
    double founderAgeUnit = 0.24;
    double activeFounderInsetMeters = std::min(shieldInsetMeters, raftInsetMeters);
    const double founderActivation = std::clamp(regime.smallFounderWeight * clampedDetailBudget, 0.0, 1.0);
    if (founderActivation > 0.02) {
        const MoltenCrustVoronoiCellHit founderHit = evaluateMoltenCrustVoronoiCell(
            offsetWorldPositionMeters(spherePositionMeters, domainWarp, moltenCrustSubFractureWarpAmplitudeMeters),
            moltenCrustSubFractureScaleMeters, planetSeed ^ moltenCrustSecondarySeedSalt);
        const double founderInsetMeters =
            founderHit.edgeDistanceMeters -
            (moltenCrustPrimaryRiftMaximumHalfWidthMeters * 0.70 * riftModulation * riftOpenness +
             0.32 * poolErosionMeters);
        founderSlabFactor =
            1.0 - founderActivation *
                      (1.0 - evaluateHermiteSmoothStep(0.0, effectiveSecondarySlabWallWidthMeters, founderInsetMeters));
        founderTiltMeters =
            evaluateRigidSlabTiltOffsetMeters(founderHit.localCellOffsetMeters, radialUpUnit, founderHit.cellHash, 0.30,
                                              0.55 * moltenCrustSubFractureScaleMeters);
        founderBuoyancyUnit = 2.0 * cellUnit(founderHit.cellHash, 0x963EE407A24BAED4ULL) - 1.0;
        founderAgeUnit = 0.14 + 0.40 * cellUnit(founderHit.cellHash, 0x517CC1B727220A95ULL);
        activeFounderInsetMeters = std::min(activeFounderInsetMeters, founderInsetMeters);
    }

    const double shieldTiltMeters =
        evaluateRigidSlabTiltOffsetMeters(shieldHit.localCellOffsetMeters, radialUpUnit, shieldHit.cellHash, 0.195,
                                          0.42 * moltenCrustLargeShieldScaleMeters);
    const double raftTiltMeters = evaluateRigidSlabTiltOffsetMeters(
        raftHit.localCellOffsetMeters, radialUpUnit, raftHit.cellHash, 0.285, 0.48 * moltenCrustRaftPlateScaleMeters);
    const double combinedBuoyancyUnit =
        std::lerp(std::lerp(2.0 * cellUnit(shieldHit.cellHash, 0x963EE407A24BAED4ULL) - 1.0,
                            2.0 * cellUnit(raftHit.cellHash, 0x963EE407A24BAED4ULL) - 1.0, effectiveMediumBreakup),
                  founderBuoyancyUnit, founderActivation);
    const double combinedTiltMeters = std::lerp(std::lerp(shieldTiltMeters, raftTiltMeters, effectiveMediumBreakup),
                                                founderTiltMeters, founderActivation);
    const double slabAgeUnit = std::clamp(
        std::lerp(std::lerp(0.55 + 0.45 * cellUnit(shieldHit.cellHash, 0x517CC1B727220A95ULL),
                            0.22 + 0.72 * cellUnit(raftHit.cellHash, 0x517CC1B727220A95ULL), effectiveMediumBreakup),
                  founderAgeUnit, founderActivation) *
                (1.0 - 0.30 * regime.upwellingIntensity) +
            0.18 * regime.compressionIntensity,
        0.0, 1.0);

    const double activeInsetMeters =
        std::lerp(shieldInsetMeters, std::min(shieldInsetMeters, raftInsetMeters), effectiveMediumBreakup);
    const double resolvedInsetMeters = std::lerp(activeInsetMeters, activeFounderInsetMeters, founderActivation);
    const double rimNormalized = (resolvedInsetMeters - (effectiveSlabWallWidthMeters + 1.40)) / 2.00;
    const double rimPressureRidge =
        std::abs(rimNormalized) < 1.0 ? ((1.0 - rimNormalized * rimNormalized) * (1.0 - rimNormalized * rimNormalized))
                                      : 0.0;

    const double basePlateElevationMeters =
        std::lerp(std::lerp(moltenCrustShieldElevationAmplitudeMeters, moltenCrustRaftElevationAmplitudeMeters,
                            effectiveMediumBreakup),
                  moltenCrustFounderElevationAmplitudeMeters, founderActivation);
    const double rawTiltedSlabTopMeters =
        basePlateElevationMeters + moltenCrustPerSlabBuoyancyAmplitudeMeters * combinedBuoyancyUnit +
        combinedTiltMeters - 0.52 * regime.upwellingIntensity - 0.65 * regime.upwellingPoolMask +
        moltenCrustCompressionRidgeBoostMeters * regime.compressionIntensity * (0.45 + 0.55 * rimPressureRidge) +
        moltenCrustTopRoughnessAmplitudeMeters * surfaceRoughnessNoise.coordinateX +
        moltenCrustRimUpCurlElevationMeters * rimPressureRidge;

    const double poolMeltoutSuppression =
        1.0 - evaluateHermiteSmoothStep(0.60, 0.92, regime.upwellingPoolMask) * riftOpenness;
    const double rawSlabElevationFactor =
        std::clamp(shieldSlabFactor * carvedMediumSlabFactor * founderSlabFactor * poolMeltoutSuppression, 0.0, 1.0);
    const double subductionOverflowMask =
        (1.0 - evaluateHermiteSmoothStep(moltenCrustSubductionOverflowFullMeters,
                                         moltenCrustSubductionOverflowStartMeters, rawTiltedSlabTopMeters)) *
        riftOpenness;
    const double slabElevationFactor =
        std::clamp(rawSlabElevationFactor * (1.0 - 0.88 * subductionOverflowMask), 0.0, 1.0);
    const double recessFloorElevationMeters = -std::lerp(
        moltenCrustSolidifiedSeamRecessMeters,
        std::lerp(moltenCrustFractureRecessMeters, moltenCrustUpwellingPoolRecessMeters, regime.upwellingPoolMask),
        riftOpenness);
    return MoltenCrustHierarchyPlateSample{
        .slabElevationFactor = slabElevationFactor,
        .subductionOverflowMask = subductionOverflowMask,
        .slabTopElevationMeters = std::max(rawTiltedSlabTopMeters, recessFloorElevationMeters + 0.05),
        .recessFloorElevationMeters = recessFloorElevationMeters,
        .primaryInsetMeters = resolvedInsetMeters,
        .slabAgeUnit = slabAgeUnit,
        .cliffRimBand = 4.0 * slabElevationFactor * (1.0 - slabElevationFactor),
        .upwellingIntensity = regime.upwellingIntensity,
        .upwellingPoolMask = regime.upwellingPoolMask,
        .compressionIntensity = regime.compressionIntensity,
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
