#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalBolideImpactCatalog.hpp"
#include "terrain-archetypes/fn/InternalOrogenicPlanetaryBasis.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::terrainArchetypes::detail {

struct BolideImpactMacroSample {
    BolideImpactPointSample point{};
    double macroSlopeGradient = 0.0;
    double macroUpwardNormalCosine = 1.0;
};

[[nodiscard]] inline double evaluateBolideRegionalPlainMeters(
    const core::Vector3Double& sphereSurfaceMeters, double vigor, double safeFilterWidthMeters, std::uint64_t seed,
    const std::array<OrogenicPlanetaryAxisFrame, 6U>& frames) noexcept {
    const double megaBasinSwellMeters =
        34.0 * evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 7'800.0, seed ^ 0x424153494E31ULL) * vigor;
    const double nyquistRille = evaluateWavelengthNyquistWeight(340.0, safeFilterWidthMeters);
    const double rilleSignal = nyquistRille > 1.0e-4 ? evaluateSharpRidgedOctave(sphereSurfaceMeters, frames[5U],
                                                                                 1'420.0, 3.4, seed ^ 0x52494C4C4531ULL)
                                                     : 0.0;
    const double sinuousRilleCarveMeters =
        -16.0 * evaluateHermiteSmoothStep(0.72, 0.97, rilleSignal) * nyquistRille * vigor;
    const double nyquistHummock = evaluateWavelengthNyquistWeight(160.0, safeFilterWidthMeters);
    const double hummockMeters =
        nyquistHummock > 1.0e-4
            ? 5.5 * nyquistHummock *
                  evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 190.0, seed ^ 0x48554D4D31ULL) * vigor
            : 0.0;
    return 45.0 + megaBasinSwellMeters + sinuousRilleCarveMeters + hummockMeters;
}

// Evaluates one 3D spherical-shell Worley crater tier over its exact 3x3x3 cell stencil (zero seams on the sphere).
inline void evaluateBolideCraterTier(std::size_t tierIndex, const core::Vector3Double& unitDirection,
                                     const core::Vector3Double& sphereSurfaceMeters, double planetRadiusMeters,
                                     double vigor, double horizontalFilterWidthMeters, std::uint64_t planetSeed,
                                     const std::array<OrogenicPlanetaryAxisFrame, 6U>& frames,
                                     BolideImpactPointSample& stateInOut) noexcept {
    const BolideCraterTierSpecification& tier = bolideCraterTierSpecifications[tierIndex];
    const double tierNyquist =
        tier.nyquistAnchorWavelengthMeters > 0.0
            ? evaluateWavelengthNyquistWeight(tier.nyquistAnchorWavelengthMeters, horizontalFilterWidthMeters)
            : 1.0;
    if (!(tierNyquist > 1.0e-4)) {
        return;
    }

    const double cellScaleMeters = tier.cellScaleMeters;
    const double inverseScale = 1.0 / cellScaleMeters;
    const auto baseX = static_cast<std::int64_t>(std::floor(sphereSurfaceMeters.coordinateX * inverseScale));
    const auto baseY = static_cast<std::int64_t>(std::floor(sphereSurfaceMeters.coordinateY * inverseScale));
    const auto baseZ = static_cast<std::int64_t>(std::floor(sphereSurfaceMeters.coordinateZ * inverseScale));
    const std::uint64_t tierSeed = planetSeed ^ tier.seedSalt;
    const double maximumShellBandMeters = 0.54 * cellScaleMeters;

    constexpr std::size_t maximumOverlaps = 4U;
    std::array<OverlappingBolideCraterRecord, maximumOverlaps> overlaps{};
    std::size_t overlapCount = 0U;

    for (std::int64_t offsetZ = -1; offsetZ <= 1; ++offsetZ) {
        for (std::int64_t offsetY = -1; offsetY <= 1; ++offsetY) {
            for (std::int64_t offsetX = -1; offsetX <= 1; ++offsetX) {
                const std::uint64_t hashZero =
                    hashLatticeCoordinates(baseX + offsetX, baseY + offsetY, baseZ + offsetZ, tierSeed);
                const std::uint64_t hashOne = mixSplitMix64Bits(hashZero ^ 0x517CC1B727220A95ULL);
                const std::uint64_t hashTwo = mixSplitMix64Bits(hashOne ^ 0x2545F4914F6CDD1DULL);
                const core::Vector3Double rawPointMeters{
                    (static_cast<double>(baseX + offsetX) + 0.14 + 0.72 * convertBitsToUnitDouble(hashZero)) *
                        cellScaleMeters,
                    (static_cast<double>(baseY + offsetY) + 0.14 + 0.72 * convertBitsToUnitDouble(hashOne)) *
                        cellScaleMeters,
                    (static_cast<double>(baseZ + offsetZ) + 0.14 + 0.72 * convertBitsToUnitDouble(hashTwo)) *
                        cellScaleMeters,
                };
                const double rawRadiusMeters = core::computeVectorLength(rawPointMeters);
                if (std::abs(rawRadiusMeters - planetRadiusMeters) > maximumShellBandMeters) {
                    continue;
                }

                // Cell-invariant secondary clustering evaluated strictly at rawPointMeters (zero boundary pops).
                double cellOccupancy = tier.occupancyProbability;
                if (tierIndex >= 3U) {
                    const double clusterSignal = evaluateHermiteSmoothStep(
                        -0.12, 0.55,
                        evaluateSmoothLatticeNoiseSigned(rawPointMeters, cellScaleMeters * 4.5,
                                                         planetSeed ^ 0x434C55535431ULL));
                    cellOccupancy = std::clamp(tier.occupancyProbability * (0.40 + 1.35 * clusterSignal), 0.10, 0.75);
                }
                const std::uint64_t hashProperty = mixSplitMix64Bits(hashTwo ^ 0x9E3779B97F4A7C15ULL);
                if (convertBitsToUnitDouble(hashProperty) > cellOccupancy) {
                    continue;
                }

                const std::uint64_t hashRadius = mixSplitMix64Bits(hashProperty ^ 0xBF58476D1CE4E5B9ULL);
                const std::uint64_t hashAge = mixSplitMix64Bits(hashRadius ^ 0x94D049BB133111EBULL);
                const std::uint64_t hashCone = mixSplitMix64Bits(hashAge ^ 0x369DEA0F31A53F85ULL);
                const double nominalRimRadiusMeters =
                    std::lerp(tier.minimumRimRadiusMeters, tier.maximumRimRadiusMeters,
                              std::pow(convertBitsToUnitDouble(hashRadius), tier.radiusPowerExponent));
                const core::Vector3Double centerUnit = core::scaleVector(rawPointMeters, 1.0 / rawRadiusMeters);

                // Full 53-bit precision chord distance ||u - c|| * R (avoids 1 - cos(theta) cancellation).
                const core::Vector3Double chordVector = core::subtractVectors(unitDirection, centerUnit);
                const double radialDistanceMeters = planetRadiusMeters * core::computeVectorLength(chordVector);
                if (radialDistanceMeters >= nominalRimRadiusMeters * tier.influenceMultiplier) {
                    continue;
                }

                const double cosineAngle = core::computeDotProduct(unitDirection, centerUnit);
                const core::Vector3Double tangentDelta =
                    core::subtractVectors(unitDirection, core::scaleVector(centerUnit, cosineAngle));
                const double tangentLength = core::computeVectorLength(tangentDelta);
                const core::Vector3Double radialTangentUnit =
                    tangentLength > 1.0e-12 ? core::scaleVector(tangentDelta, 1.0 / tangentLength)
                                            : sanitizeUnitDirectionVector(core::computeCrossProduct(
                                                  centerUnit, std::abs(centerUnit.coordinateY) < 0.85
                                                                  ? core::Vector3Double{0.0, 1.0, 0.0}
                                                                  : core::Vector3Double{1.0, 0.0, 0.0}));

                const OverlappingBolideCraterRecord candidate{
                    .centerUnit = centerUnit,
                    .radialTangentUnit = radialTangentUnit,
                    .radialDistanceMeters = radialDistanceMeters,
                    .nominalRimRadiusMeters = nominalRimRadiusMeters,
                    .craterAgeFraction = convertBitsToUnitDouble(hashAge),
                    .coneFlankStrength = tier.maximumConeFlankStrength *
                                         evaluateHermiteSmoothStep(0.36, 0.90, convertBitsToUnitDouble(hashCone)),
                    .craterSeed = hashProperty,
                };
                if (overlapCount < maximumOverlaps) {
                    overlaps[overlapCount++] = candidate;
                } else {
                    std::size_t farthestSlot = 0U;
                    double farthestRatio = overlaps[0U].radialDistanceMeters / overlaps[0U].nominalRimRadiusMeters;
                    for (std::size_t slot = 1U; slot < maximumOverlaps; ++slot) {
                        const double ratio =
                            overlaps[slot].radialDistanceMeters / overlaps[slot].nominalRimRadiusMeters;
                        if (ratio > farthestRatio) {
                            farthestRatio = ratio;
                            farthestSlot = slot;
                        }
                    }
                    if (candidate.radialDistanceMeters / candidate.nominalRimRadiusMeters < farthestRatio) {
                        overlaps[farthestSlot] = candidate;
                    }
                }
            }
        }
    }

    for (std::size_t overlapIndex = 1U; overlapIndex < overlapCount; ++overlapIndex) {
        const OverlappingBolideCraterRecord key = overlaps[overlapIndex];
        std::size_t insertIndex = overlapIndex;
        while (insertIndex > 0U && overlaps[insertIndex - 1U].craterAgeFraction < key.craterAgeFraction) {
            overlaps[insertIndex] = overlaps[insertIndex - 1U];
            --insertIndex;
        }
        overlaps[insertIndex] = key;
    }
    for (std::size_t overlapIndex = 0U; overlapIndex < overlapCount; ++overlapIndex) {
        const OverlappingBolideCraterRecord& record = overlaps[overlapIndex];
        double localCenterBaseMeters = stateInOut.reliefMeters;
        if (tier.flattenCavityAgainstParentBase && record.radialDistanceMeters < record.nominalRimRadiusMeters * 1.56) {
            localCenterBaseMeters =
                evaluateBolideRegionalPlainMeters(core::scaleVector(record.centerUnit, planetRadiusMeters), vigor,
                                                  horizontalFilterWidthMeters, planetSeed, frames);
        }
        compositeSingleBolideCrater(record, tier, vigor, tierNyquist, horizontalFilterWidthMeters,
                                    localCenterBaseMeters, frames, stateInOut);
    }
}

[[nodiscard]] inline BolideImpactPointSample evaluateBolideImpactPoint(
    const core::Vector3Double& unitDirection, const WorldArchetypeContext& worldContext,
    double horizontalFilterWidthMeters, const std::array<OrogenicPlanetaryAxisFrame, 6U>& frames) noexcept {
    const double planetRadiusMeters =
        (std::isfinite(worldContext.planetRadiusMeters) && worldContext.planetRadiusMeters > 0.0)
            ? worldContext.planetRadiusMeters
            : defaultPlanetRadiusMeters;
    const core::Vector3Double sphereSurfaceMeters = core::scaleVector(unitDirection, planetRadiusMeters);
    const double safeFilterWidthMeters = sanitizeNonNegativeDouble(horizontalFilterWidthMeters);
    const double vigor = computeBolideImpactVigor(worldContext);
    BolideImpactPointSample sample{};
    sample.reliefMeters = evaluateBolideRegionalPlainMeters(sphereSurfaceMeters, vigor, safeFilterWidthMeters,
                                                            worldContext.planetSeed, frames);
    sample.rimReferenceElevationOffsetMeters = sample.reliefMeters;
    for (std::size_t tierIndex = 0U; tierIndex < bolideCraterTierSpecifications.size(); ++tierIndex) {
        evaluateBolideCraterTier(tierIndex, unitDirection, sphereSurfaceMeters, planetRadiusMeters, vigor,
                                 safeFilterWidthMeters, worldContext.planetSeed, frames, sample);
    }
    const double nyquistMicroRegolith = evaluateWavelengthNyquistWeight(26.0, safeFilterWidthMeters);
    if (nyquistMicroRegolith > 1.0e-4) {
        sample.reliefMeters +=
            1.25 * nyquistMicroRegolith *
            evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 24.0, worldContext.planetSeed ^ 0x5245474F31ULL) *
            (1.0 - 0.65 * sample.craterFloorMask);
    }
    return sample;
}

[[nodiscard]] inline BolideImpactMacroSample evaluateBolideImpactMacroSample(
    const core::Vector3Double& queryPositionMeters, const WorldArchetypeContext& worldContext,
    double horizontalFilterWidthMeters) noexcept {
    const core::Vector3Double unitDirection = sanitizeUnitDirectionVector(
        core::finitePosition(queryPositionMeters) && core::computeVectorLength(queryPositionMeters) > 1.0
            ? queryPositionMeters
            : worldContext.unitDirection);
    const double planetRadiusMeters =
        (std::isfinite(worldContext.planetRadiusMeters) && worldContext.planetRadiusMeters > 0.0)
            ? worldContext.planetRadiusMeters
            : defaultPlanetRadiusMeters;
    const auto& frames = buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ bolideImpactFrameSeedSalt);
    const BolideImpactPointSample center =
        evaluateBolideImpactPoint(unitDirection, worldContext, horizontalFilterWidthMeters, frames);

    core::Vector3Double eastTangent{}, northTangent{};
    core::computeLocalEastNorthTangents(unitDirection, eastTangent, northTangent);
    const double probeStepMeters = std::clamp(0.45 * horizontalFilterWidthMeters, 1.5, 24.0);
    const double angularStepRadians = probeStepMeters / planetRadiusMeters;
    const core::Vector3Double eastDirection = sanitizeUnitDirectionVector(
        core::addVectors(unitDirection, core::scaleVector(eastTangent, angularStepRadians)));
    const core::Vector3Double northDirection = sanitizeUnitDirectionVector(
        core::addVectors(unitDirection, core::scaleVector(northTangent, angularStepRadians)));
    const double slopeGradient = std::hypot(
        (evaluateBolideImpactPoint(eastDirection, worldContext, horizontalFilterWidthMeters, frames).reliefMeters -
         center.reliefMeters) /
            probeStepMeters,
        (evaluateBolideImpactPoint(northDirection, worldContext, horizontalFilterWidthMeters, frames).reliefMeters -
         center.reliefMeters) /
            probeStepMeters);
    return {center, slopeGradient, 1.0 / std::sqrt(1.0 + slopeGradient * slopeGradient)};
}

} // namespace derivean::engine::terrainArchetypes::detail
