#pragma once

#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "crustal-impacts/schema/AzimuthalHarmonicBasis.hpp"
#include "crustal-impacts/schema/ImpactCraterRecord.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::crustalImpacts {
namespace detail {

// 32-entry unit-circle phase lookup table (11.25-degree resolution) so azimuthal harmonics avoid runtime sin/cos calls.
inline constexpr std::array<double, 32U> unitCirclePhaseCosines{
    1.0,
    0.9807852804032304,
    0.9238795325112867,
    0.8314696123025452,
    0.7071067811865476,
    0.5555702330196023,
    0.3826834323650898,
    0.1950903220161283,
    0.0,
    -0.1950903220161282,
    -0.3826834323650897,
    -0.5555702330196021,
    -0.7071067811865475,
    -0.8314696123025452,
    -0.9238795325112867,
    -0.9807852804032304,
    -1.0,
    -0.9807852804032304,
    -0.9238795325112868,
    -0.8314696123025455,
    -0.7071067811865477,
    -0.5555702330196023,
    -0.3826834323650899,
    -0.1950903220161287,
    0.0,
    0.1950903220161283,
    0.3826834323650896,
    0.5555702330196020,
    0.7071067811865474,
    0.8314696123025451,
    0.9238795325112865,
    0.9807852804032304,
};

inline constexpr std::array<double, 32U> unitCirclePhaseSines{
    0.0,
    0.1950903220161283,
    0.3826834323650898,
    0.5555702330196022,
    0.7071067811865475,
    0.8314696123025452,
    0.9238795325112867,
    0.9807852804032304,
    1.0,
    0.9807852804032304,
    0.9238795325112868,
    0.8314696123025453,
    0.7071067811865476,
    0.5555702330196023,
    0.3826834323650899,
    0.1950903220161286,
    0.0,
    -0.1950903220161283,
    -0.3826834323650896,
    -0.5555702330196020,
    -0.7071067811865475,
    -0.8314696123025452,
    -0.9238795325112867,
    -0.9807852804032304,
    -1.0,
    -0.9807852804032304,
    -0.9238795325112868,
    -0.8314696123025453,
    -0.7071067811865477,
    -0.5555702330196024,
    -0.3826834323650899,
    -0.1950903220161287,
};

[[nodiscard]] inline std::uint32_t canonicalFloatBits(float value) noexcept {
    return value == 0.0F ? 0U : std::bit_cast<std::uint32_t>(value);
}

[[nodiscard]] inline double evaluatePhaseShiftedHarmonic(double cosineMode, double sineMode,
                                                         std::uint64_t seedBits) noexcept {
    const std::size_t phaseSlot = static_cast<std::size_t>(seedBits & 31ULL);
    return cosineMode * unitCirclePhaseCosines[phaseSlot] + sineMode * unitCirclePhaseSines[phaseSlot];
}

[[nodiscard]] inline AzimuthalHarmonicBasis buildAzimuthalHarmonicBasisUpToSeven(double cosineAngle,
                                                                                 double sineAngle) noexcept {
    AzimuthalHarmonicBasis basis{};
    basis.cosines[0U] = 1.0;
    basis.sines[0U] = 0.0;
    basis.cosines[1U] = cosineAngle;
    basis.sines[1U] = sineAngle;
    const double twiceCosine = 2.0 * cosineAngle;
    for (std::size_t order = 2U; order <= 7U; ++order) {
        basis.cosines[order] = twiceCosine * basis.cosines[order - 1U] - basis.cosines[order - 2U];
        basis.sines[order] = twiceCosine * basis.sines[order - 1U] - basis.sines[order - 2U];
    }
    return basis;
}

inline void extendAzimuthalHarmonicBasisToThirteen(AzimuthalHarmonicBasis& basis) noexcept {
    const double twiceCosine = 2.0 * basis.cosines[1U];
    for (std::size_t order = 8U; order < basis.cosines.size(); ++order) {
        basis.cosines[order] = twiceCosine * basis.cosines[order - 1U] - basis.cosines[order - 2U];
        basis.sines[order] = twiceCosine * basis.sines[order - 1U] - basis.sines[order - 2U];
    }
}

[[nodiscard]] inline AzimuthalHarmonicBasis buildAzimuthalHarmonicBasis(double cosineAngle, double sineAngle) noexcept {
    AzimuthalHarmonicBasis basis = buildAzimuthalHarmonicBasisUpToSeven(cosineAngle, sineAngle);
    extendAzimuthalHarmonicBasisToThirteen(basis);
    return basis;
}

[[nodiscard]] inline double evaluateEjectaRayHarmonicFromBasis(const AzimuthalHarmonicBasis& harmonics,
                                                               std::uint64_t raySeed) noexcept {
    return 0.15 * evaluatePhaseShiftedHarmonic(harmonics.cosines[3U], harmonics.sines[3U], raySeed) +
           0.14 * evaluatePhaseShiftedHarmonic(harmonics.cosines[5U], harmonics.sines[5U], raySeed >> 10U) +
           0.12 * evaluatePhaseShiftedHarmonic(harmonics.cosines[7U], harmonics.sines[7U], raySeed >> 15U) +
           0.09 * evaluatePhaseShiftedHarmonic(harmonics.cosines[9U], harmonics.sines[9U], raySeed >> 20U) +
           0.06 * evaluatePhaseShiftedHarmonic(harmonics.cosines[11U], harmonics.sines[11U], raySeed >> 25U) +
           0.05 * evaluatePhaseShiftedHarmonic(harmonics.cosines[13U], harmonics.sines[13U], raySeed >> 30U);
}

} // namespace detail

// Immutable birth morphology identity shared across live Day-Time bolides and committed planetary macro craters.
[[nodiscard]] std::uint64_t computeImmutableBirthMorphologySeed(const core::Vector3Double& birthDirectionUnit,
                                                                double rimRadiusMeters, double impactAngleRadians,
                                                                double impactAzimuthRadians) noexcept;

// Drift-invariant crater aftermath seed: uses immutable birth morphologySeed when populated, or falls back strictly
// to advection-invariant birth dimensions (never drifting world coordinates or transported azimuth).
[[nodiscard]] std::uint64_t computeCraterAftermathSeed(const ImpactCraterRecord& crater) noexcept;

// Compact-support C^1 radial kernel on s in [0, 1] with peak +1 at s = 0, zero value & slope at s = 1, and exact
// analytical zero 2D polar volume integral: integral_0^1 K(s) * s ds == 0 to machine precision.
[[nodiscard]] inline double evaluateZeroNetVolumeRadialKernel(double normalizedDistanceSquared,
                                                              double coreRadiusFraction) noexcept {
    if (!(normalizedDistanceSquared < 1.0) || !(coreRadiusFraction > 0.0) || !(coreRadiusFraction < 1.0)) {
        return 0.0;
    }
    const double outerDelta = 1.0 - normalizedDistanceSquared;
    const double outerTerm = outerDelta * outerDelta;
    const double coreSquared = coreRadiusFraction * coreRadiusFraction;
    double innerTerm = 0.0;
    if (normalizedDistanceSquared < coreSquared) {
        const double innerDelta = 1.0 - normalizedDistanceSquared / coreSquared;
        innerTerm = innerDelta * innerDelta;
    }
    return (innerTerm - coreSquared * outerTerm) / (1.0 - coreSquared);
}

// Planar-faceted angular 5-plane cleaved rock block on unit disk (normalizedX^2 + normalizedY^2 < 1) with tilted
// fracture roof, steep cleavage flanks, guaranteed interior support (edge radius < 0.75 for coreRadiusFraction <=
// 0.46), and exact per-seed 128-ray polar volume balance against the shallow settle collar (< 0.25% worst, < 0.05%
// mean across 32 seeds).
void evaluateAngularCleavedBlockKernel(double normalizedX, double normalizedY, double coreRadiusFraction,
                                       std::uint64_t blockSeed, double& heightFactorOut,
                                       double& rockInteriorOut) noexcept;

} // namespace derivean::simulation::crustalImpacts
