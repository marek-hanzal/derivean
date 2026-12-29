#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::engine::terrainArchetypes::detail {

struct PitAndMoundDipoleSample {
    double elevationDeltaMeters = 0.0;
    double moundKnollMask = 0.0;
    double cradlePitMask = 0.0;
    double moundSlumpMask = 0.0;
};

// Asymmetric paired dipole pit-and-mound root-throw micro-topography field (Schaetzl et al. 1989; Ulanova 2000;
// docs/credits.md): steeper upturned front slump face bordering the crescent cradle pit and gentler mossy trailing back
// slope. Compact C2 kernels (1 - r^2)^3 stay strictly inside the 3x3 lattice stencil for zero cell-boundary creases.
[[nodiscard]] inline PitAndMoundDipoleSample evaluatePairedPitAndMoundDipoleField(
    double coordinateAcrossMeters, double coordinateAlongMeters, double cellSpacingMeters,
    double prevailingAzimuthRadians, double moundHeightMeters, double pitDepthMeters,
    std::uint64_t fieldSeed) noexcept {
    const double scaledAcross = coordinateAcrossMeters / cellSpacingMeters;
    const double scaledAlong = coordinateAlongMeters / cellSpacingMeters;
    const double floorAcross = std::floor(scaledAcross);
    const double floorAlong = std::floor(scaledAlong);
    const std::int64_t baseCellAcross = static_cast<std::int64_t>(floorAcross);
    const std::int64_t baseCellAlong = static_cast<std::int64_t>(floorAlong);
    const double localAcross = scaledAcross - floorAcross;
    const double localAlong = scaledAlong - floorAlong;

    double elevationDeltaSum = 0.0;
    double moundMaskSum = 0.0;
    double pitMaskSum = 0.0;
    double slumpMaskSum = 0.0;

    for (std::int64_t offsetAlong = -1; offsetAlong <= 1; ++offsetAlong) {
        for (std::int64_t offsetAcross = -1; offsetAcross <= 1; ++offsetAcross) {
            const std::uint64_t cellHash =
                hashLatticeCoordinates(baseCellAcross + offsetAcross, baseCellAlong + offsetAlong, 0, fieldSeed);
            const std::uint64_t hashAlong = mixSplitMix64Bits(cellHash ^ 0x517CC1B727220A95ULL);
            const std::uint64_t hashAzimuth = mixSplitMix64Bits(hashAlong ^ 0x2545F4914F6CDD1DULL);
            const std::uint64_t hashStrength = mixSplitMix64Bits(hashAzimuth ^ 0x94D049BB133111EBULL);
            if (convertBitsToUnitDouble(mixSplitMix64Bits(hashStrength)) < 0.14) {
                continue;
            }
            const double strengthScale = 0.68 + 0.44 * convertBitsToUnitDouble(hashStrength);
            const double centerAcross =
                static_cast<double>(offsetAcross) + 0.24 + 0.52 * convertBitsToUnitDouble(cellHash);
            const double centerAlong =
                static_cast<double>(offsetAlong) + 0.24 + 0.52 * convertBitsToUnitDouble(hashAlong);
            const double relativeAcross = localAcross - centerAcross;
            const double relativeAlong = localAlong - centerAlong;
            if (relativeAcross * relativeAcross + relativeAlong * relativeAlong > 0.28) {
                continue;
            }

            const double azimuthRadians =
                prevailingAzimuthRadians + (2.0 * convertBitsToUnitDouble(hashAzimuth) - 1.0) * 1.10;
            const double cosineAzimuth = std::cos(azimuthRadians);
            const double sineAzimuth = std::sin(azimuthRadians);
            const double alongFall = relativeAcross * cosineAzimuth + relativeAlong * sineAzimuth;
            const double crossFall = -relativeAcross * sineAzimuth + relativeAlong * cosineAzimuth;

            // Asymmetric root-throw mound: steep upturned front face (radius 0.155) & gentle mossy back slope (0.310).
            const double moundRelativeAlong = alongFall - 0.115;
            const double moundAlongRadius = moundRelativeAlong < 0.0 ? 0.155 : 0.310;
            const double moundNormalizedAlong = moundRelativeAlong / moundAlongRadius;
            const double moundNormalizedCross = crossFall / 0.315;
            const double moundSquaredRadius =
                moundNormalizedAlong * moundNormalizedAlong + moundNormalizedCross * moundNormalizedCross;
            if (moundSquaredRadius < 1.0) {
                const double oneMinusSquared = 1.0 - moundSquaredRadius;
                const double kernel = oneMinusSquared * oneMinusSquared * oneMinusSquared;
                elevationDeltaSum += moundHeightMeters * strengthScale * kernel;
                moundMaskSum += strengthScale * kernel;
                const double steepFrontFace = evaluateHermiteSmoothStep(-0.92, -0.35, moundNormalizedAlong) *
                                              (1.0 - evaluateHermiteSmoothStep(-0.32, 0.08, moundNormalizedAlong));
                slumpMaskSum += strengthScale * kernel * steepFrontFace;
            }

            // Crescent cradle pit hugging the steep upturned front face of the root-throw mound.
            const double crescentArcShift = 0.052 * std::min((crossFall * crossFall) / 0.0841, 1.0);
            const double pitNormalizedAlong = (alongFall + 0.150 - crescentArcShift) / 0.205;
            const double pitNormalizedCross = crossFall / 0.295;
            const double pitSquaredRadius =
                pitNormalizedAlong * pitNormalizedAlong + pitNormalizedCross * pitNormalizedCross;
            if (pitSquaredRadius < 1.0) {
                const double oneMinusSquared = 1.0 - pitSquaredRadius;
                const double kernel = oneMinusSquared * oneMinusSquared * oneMinusSquared;
                elevationDeltaSum -= pitDepthMeters * strengthScale * kernel;
                pitMaskSum += strengthScale * kernel;
            }
        }
    }

    return PitAndMoundDipoleSample{
        .elevationDeltaMeters = std::clamp(elevationDeltaSum, -1.35 * pitDepthMeters, 1.35 * moundHeightMeters),
        .moundKnollMask = std::clamp(moundMaskSum, 0.0, 1.0),
        .cradlePitMask = std::clamp(pitMaskSum, 0.0, 1.0),
        .moundSlumpMask = std::clamp(slumpMaskSum * 2.1, 0.0, 1.0),
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
