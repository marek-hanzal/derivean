#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalBolideCraterCellHelpers.hpp"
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

    std::array<OverlappingBolideCraterRecord, maximumBolideOverlapsPerTier> overlaps{};
    std::array<std::size_t, maximumBolideOverlapsPerTier> overlapSourceIndices{};
    std::size_t overlapCount = 0U;

    for (std::int64_t offsetZ = -1; offsetZ <= 1; ++offsetZ) {
        for (std::int64_t offsetY = -1; offsetY <= 1; ++offsetY) {
            for (std::int64_t offsetX = -1; offsetX <= 1; ++offsetX) {
                const SampledBolideCraterCell sampledCell =
                    trySampleBolideCraterCell(baseX + offsetX, baseY + offsetY, baseZ + offsetZ, tierIndex, tier,
                                              planetRadiusMeters, planetSeed, tierSeed, maximumShellBandMeters);
                if (!sampledCell.valid) {
                    continue;
                }
                // Full 53-bit precision chord distance ||u - c|| * R (avoids 1 - cos(theta) cancellation).
                const core::Vector3Double chordVector = core::subtractVectors(unitDirection, sampledCell.centerUnit);
                const double radialDistanceMeters = planetRadiusMeters * core::computeVectorLength(chordVector);
                if (radialDistanceMeters >= sampledCell.nominalRimRadiusMeters * tier.influenceMultiplier) {
                    continue;
                }
                const OverlappingBolideCraterRecord candidate = buildOverlappingBolideCraterRecord(
                    unitDirection, sampledCell.centerUnit, radialDistanceMeters, sampledCell.nominalRimRadiusMeters,
                    sampledCell.craterAgeFraction, sampledCell.coneFlankStrength, sampledCell.craterSeed);
                insertOverlappingBolideCrater(candidate, 0U, overlaps, overlapSourceIndices, overlapCount);
            }
        }
    }

    sortOverlappingBolideCratersByAgeDescending(overlaps, overlapSourceIndices, overlapCount);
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

    core::Vector3Double eastTangent{};
    core::Vector3Double northTangent{};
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
