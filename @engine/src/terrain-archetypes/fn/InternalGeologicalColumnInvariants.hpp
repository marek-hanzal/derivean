#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalRecipeConstants.hpp"
#include "terrain-archetypes/fn/InternalSubBedLookupTable.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalColumnStack.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

// Column-constant invariants hoisted once per 2D column (361x per brick instead of 10,127x per brick), eliminating
// per-voxel std::cos/std::sin, SplitMix64 seed hashes, sub-bed table TLS lookups, and constant sphere dot products.
struct PreparedColumnVolumeStackInvariants {
    // Pass 1 hoisted column scalars and optional constant Y-column sphere projections.
    double foldAmplitudeMeters = 0.0;
    double seedFoldPhase = 0.0;
    double effectiveFaultThrowMeters = 0.0;
    double seedFaultPhase = 0.0;
    double radialUpliftShiftMeters = 0.0;
    double effectiveFabricAnisotropy = 0.0;
    double fabricAlongDeltaScale = 0.0;
    double fabricAcrossDeltaScale = 0.0;
    double effectiveWindAnisotropy = 0.0;
    std::array<double, 3U> constantSphereDipMeters{};
    std::array<double, 3U> constantSphereStrikeMeters{};
    bool hasFolds = false;
    bool hasConstantSphereProjections = false;

    // Pass 2 hoisted sub-bed lookup table pointer and harmonic phase offsets.
    const SubBedLookupEntry* subBedTable = nullptr;
    double strataPhasePrimary = 0.0;
    double strataPhaseSecondary = 0.0;

    // Pass 3 & Pass 4 hoisted exposure, conjugate fracture azimuth trig, and joint phase offsets.
    double fluidExclusion = 1.0;
    double columnCarvingGate = 1.0;
    double exposureAmplifier = 1.0;
    double brittleDamage = 0.0;
    double damageApertureAmplifier = 0.85;
    double cosineConjugateAzimuth = 1.0;
    double sineConjugateAzimuth = 0.0;
    std::array<double, 3U> jointPhaseOffsets{};
    double maximumOuterCreviceDepthMeters = 0.0;
};

[[nodiscard]] inline PreparedColumnVolumeStackInvariants prepareColumnVolumeStackInvariants(
    const PreparedGeologicalColumnStack& preparedColumn, const PreparedGeologicalRecipeConstants& constants,
    const core::Vector3Double* constantSphereMeters = nullptr) noexcept {
    constexpr double twoPi = 2.0 * std::numbers::pi;
    constexpr double degreesToRadians = std::numbers::pi / 180.0;

    PreparedColumnVolumeStackInvariants invariants{};
    const double strainIntensity =
        sanitizeNonNegativeDouble(static_cast<double>(preparedColumn.effectiveStrainIntensity));
    invariants.foldAmplitudeMeters =
        constants.foldBaseAmplitudeMeters * (1.0 + constants.tectonicStrainAmplification * strainIntensity);
    invariants.hasFolds = constants.hasFolds && invariants.foldAmplitudeMeters > 1.0e-6;
    if (invariants.hasFolds) {
        invariants.seedFoldPhase =
            twoPi * convertBitsToUnitDouble(mixSplitMix64Bits(preparedColumn.planetSeed ^ 0x464F4C44ULL));
    }
    invariants.brittleDamage = sanitizeClampedUnitDouble(static_cast<double>(preparedColumn.effectiveBrittleDamage));
    if (constants.hasFaults) {
        invariants.seedFaultPhase =
            twoPi * convertBitsToUnitDouble(mixSplitMix64Bits(preparedColumn.planetSeed ^ 0x4641554C5450ULL));
        const double tectonicThrowMultiplier = 1.0 + 0.65 * invariants.brittleDamage + 0.35 * strainIntensity;
        invariants.effectiveFaultThrowMeters = constants.rawFaultThrowMeters * tectonicThrowMultiplier *
                                               static_cast<double>(preparedColumn.signedConvergenceDirection);
    }
    if (constants.radialUpliftGain > 1.0e-6) {
        const double localUpliftMeters =
            std::max(0.0, sanitizeFiniteDouble(preparedColumn.localMacroReliefMeters, 0.0) -
                              constants.radialUpliftReferenceOffsetMeters);
        if (localUpliftMeters > 1.0e-4) {
            invariants.radialUpliftShiftMeters =
                constants.radialUpliftGain * (localUpliftMeters + 0.0022 * localUpliftMeters * localUpliftMeters);
        }
    }

    const double fabricStrength =
        sanitizeClampedUnitDouble(static_cast<double>(preparedColumn.fabricAnisotropyStrength));
    const double windStrength = sanitizeClampedUnitDouble(static_cast<double>(preparedColumn.windAnisotropyStrength));
    invariants.effectiveFabricAnisotropy =
        std::clamp(fabricStrength * constants.fabricAnisotropyStrengthScale, 0.0, 1.5);
    if (invariants.effectiveFabricAnisotropy > 1.0e-5) {
        invariants.fabricAlongDeltaScale = 1.0 / (1.0 + 0.85 * invariants.effectiveFabricAnisotropy) - 1.0;
        invariants.fabricAcrossDeltaScale = 0.30 * invariants.effectiveFabricAnisotropy;
    }
    invariants.effectiveWindAnisotropy = std::clamp(windStrength * constants.windAnisotropyErosionScale, 0.0, 1.5);

    if (constantSphereMeters != nullptr) {
        const bool hasHoistedAxes = preparedColumn.constantDipAxisCount > 0U;
        const std::size_t axisCount =
            hasHoistedAxes ? std::min<std::size_t>(preparedColumn.constantDipAxisCount, 3U) : 1U;
        for (std::size_t slot = 0U; slot < axisCount; ++slot) {
            const core::Vector3Double& dipAxis =
                hasHoistedAxes ? preparedColumn.constantDipAxes[slot] : preparedColumn.dipAxisUnit;
            const core::Vector3Double& strikeAxis =
                hasHoistedAxes ? preparedColumn.constantStrikeAxes[slot] : preparedColumn.strikeAxisUnit;
            invariants.constantSphereDipMeters[slot] = core::computeDotProduct(*constantSphereMeters, dipAxis);
            invariants.constantSphereStrikeMeters[slot] = core::computeDotProduct(*constantSphereMeters, strikeAxis);
        }
        invariants.hasConstantSphereProjections = true;
    }

    const std::uint64_t strataSeed = preparedColumn.strataSeed != 0U
                                         ? preparedColumn.strataSeed
                                         : mixSplitMix64Bits(preparedColumn.planetSeed ^ 0x53545241544132ULL);
    invariants.strataPhasePrimary = preparedColumn.strataSeed != 0U ? preparedColumn.strataPhasePrimary
                                                                    : twoPi * convertBitsToUnitDouble(strataSeed);
    invariants.strataPhaseSecondary = preparedColumn.strataSeed != 0U
                                          ? preparedColumn.strataPhaseSecondary
                                          : twoPi * convertBitsToUnitDouble(mixSplitMix64Bits(strataSeed));
    invariants.subBedTable = acquireSubBedLookupTable(strataSeed).data();

    const double localFluidMask = sanitizeClampedUnitDouble(static_cast<double>(preparedColumn.localSurfaceFluidMask));
    invariants.fluidExclusion = 1.0 - evaluateHermiteSmoothStep(0.04, 0.28, localFluidMask);
    invariants.columnCarvingGate =
        sanitizeClampedUnitDouble(static_cast<double>(preparedColumn.localDifferentialCarvingGate)) *
        invariants.fluidExclusion;
    invariants.exposureAmplifier =
        1.0 + 0.20 * sanitizeClampedUnitDouble(static_cast<double>(preparedColumn.erosionExposureIntensity));

    invariants.damageApertureAmplifier = 0.85 + 0.55 * invariants.brittleDamage;
    if (constants.jointSetCount > 0U && constants.fractureApertureMeters > 1.0e-4 &&
        constants.threeDimensionalLodGate > 1.0e-6 && invariants.columnCarvingGate > 1.0e-6) {
        const double fabricAlignmentFactor =
            std::clamp(fabricStrength * constants.fabricJointAlignmentStrength, 0.0, 1.0);
        const double conjugateAzimuthRadians = (30.0 - 12.0 * fabricAlignmentFactor) * degreesToRadians;
        invariants.cosineConjugateAzimuth = std::cos(conjugateAzimuthRadians);
        invariants.sineConjugateAzimuth = std::sin(conjugateAzimuthRadians);
        for (std::uint32_t jointSetIndex = 0U; jointSetIndex < constants.jointSetCount; ++jointSetIndex) {
            const std::uint64_t jointWarpSeed =
                preparedColumn.planetSeed ^
                (0x4A4F494E5431ULL + static_cast<std::uint64_t>(jointSetIndex) * 0x9E3779B9ULL);
            invariants.jointPhaseOffsets[jointSetIndex] =
                twoPi * convertBitsToUnitDouble(mixSplitMix64Bits(jointWarpSeed));
        }
        constexpr double creviceWallSlope = 0.14;
        const double upperHalfAperture = 0.5 * constants.fractureApertureMeters * invariants.damageApertureAmplifier *
                                         invariants.columnCarvingGate * constants.threeDimensionalLodGate;
        invariants.maximumOuterCreviceDepthMeters = 2.6 * (upperHalfAperture / creviceWallSlope);
    }
    return invariants;
}

} // namespace derivean::engine::terrainArchetypes::detail
