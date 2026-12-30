#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalBolideCraterCellHelpers.hpp"
#include "terrain-archetypes/fn/InternalBolideImpactCatalog.hpp"
#include "terrain-archetypes/fn/InternalBolideImpactField.hpp"
#include "terrain-archetypes/fn/InternalBolideTileCraterPreparation.hpp"
#include "terrain-archetypes/fn/InternalOrogenicPlanetaryBasis.hpp"
#include "terrain-archetypes/schema/PreparedBolideTileCraterList.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::terrainArchetypes::detail {

// Highway SIMD SoA chord culling over prepared tile crater buckets, preserving exact ascending craterIndex order for
// 100% bitwise parity with scalar evaluation.
inline void evaluateBolideCraterTierPrepared(std::size_t tierIndex, const core::Vector3Double& unitDirection,
                                             const core::Vector3Double& sphereSurfaceMeters, double planetRadiusMeters,
                                             double vigor, double horizontalFilterWidthMeters, std::uint64_t planetSeed,
                                             const std::array<OrogenicPlanetaryAxisFrame, 6U>& frames,
                                             const PreparedBolideTileCraterList::TierBucket& bucket,
                                             BolideImpactPointSample& stateInOut) noexcept {
    if (!bucket.prepared) {
        evaluateBolideCraterTier(tierIndex, unitDirection, sphereSurfaceMeters, planetRadiusMeters, vigor,
                                 horizontalFilterWidthMeters, planetSeed, frames, stateInOut);
        return;
    }
    if (bucket.craterCount == 0U) {
        return;
    }

    const BolideCraterTierSpecification& tier = bolideCraterTierSpecifications[tierIndex];
    const double tierNyquist =
        tier.nyquistAnchorWavelengthMeters > 0.0
            ? evaluateWavelengthNyquistWeight(tier.nyquistAnchorWavelengthMeters, horizontalFilterWidthMeters)
            : 1.0;
    if (!(tierNyquist > 1.0e-4)) {
        return;
    }

    std::array<OverlappingBolideCraterRecord, maximumBolideOverlapsPerTier> overlaps{};
    std::array<std::size_t, maximumBolideOverlapsPerTier> overlapSourceIndices{};
    std::size_t overlapCount = 0U;

    namespace highway = hwy::HWY_NAMESPACE;
    const highway::ScalableTag<double> doubleTag;
    const std::size_t laneCount = highway::Lanes(doubleTag);
    const auto queryX = highway::Set(doubleTag, unitDirection.coordinateX);
    const auto queryY = highway::Set(doubleTag, unitDirection.coordinateY);
    const auto queryZ = highway::Set(doubleTag, unitDirection.coordinateZ);
    for (std::size_t baseIndex = 0U; baseIndex < bucket.craterCount; baseIndex += laneCount) {
        const auto deltaX = highway::Sub(queryX, highway::LoadU(doubleTag, &bucket.centerUnitX[baseIndex]));
        const auto deltaY = highway::Sub(queryY, highway::LoadU(doubleTag, &bucket.centerUnitY[baseIndex]));
        const auto deltaZ = highway::Sub(queryZ, highway::LoadU(doubleTag, &bucket.centerUnitZ[baseIndex]));
        const auto chordSquaredVector =
            highway::MulAdd(deltaX, deltaX, highway::MulAdd(deltaY, deltaY, highway::Mul(deltaZ, deltaZ)));
        const auto hitMask =
            highway::Lt(chordSquaredVector, highway::LoadU(doubleTag, &bucket.influenceChordSquared[baseIndex]));
        if (highway::AllFalse(doubleTag, hitMask)) {
            continue;
        }
        const std::size_t chunkEnd = std::min(baseIndex + laneCount, bucket.craterCount);
        for (std::size_t craterIndex = baseIndex; craterIndex < chunkEnd; ++craterIndex) {
            const core::Vector3Double centerUnit{bucket.centerUnitX[craterIndex], bucket.centerUnitY[craterIndex],
                                                 bucket.centerUnitZ[craterIndex]};
            const double chordSquared =
                core::computeVectorLengthSquared(core::subtractVectors(unitDirection, centerUnit));
            if (chordSquared >= bucket.influenceChordSquared[craterIndex]) {
                continue;
            }
            const auto& payload = bucket.payloads[craterIndex];
            const double radialDistanceMeters = planetRadiusMeters * std::sqrt(chordSquared);
            if (radialDistanceMeters >= payload.nominalRimRadiusMeters * tier.influenceMultiplier) {
                continue;
            }
            const OverlappingBolideCraterRecord candidate = buildOverlappingBolideCraterRecord(
                unitDirection, centerUnit, radialDistanceMeters, payload.nominalRimRadiusMeters,
                payload.craterAgeFraction, payload.coneFlankStrength, payload.craterSeed);
            insertOverlappingBolideCrater(candidate, craterIndex, overlaps, overlapSourceIndices, overlapCount);
        }
    }

    sortOverlappingBolideCratersByAgeDescending(overlaps, overlapSourceIndices, overlapCount);
    const double nyquistRille =
        tier.flattenCavityAgainstParentBase ? evaluateWavelengthNyquistWeight(340.0, horizontalFilterWidthMeters) : 0.0;
    const double nyquistHummock =
        tier.flattenCavityAgainstParentBase ? evaluateWavelengthNyquistWeight(160.0, horizontalFilterWidthMeters) : 0.0;
    for (std::size_t overlapIndex = 0U; overlapIndex < overlapCount; ++overlapIndex) {
        const OverlappingBolideCraterRecord& record = overlaps[overlapIndex];
        double localCenterBaseMeters = stateInOut.reliefMeters;
        if (tier.flattenCavityAgainstParentBase && record.radialDistanceMeters < record.nominalRimRadiusMeters * 1.56) {
            const auto& payload = bucket.payloads[overlapSourceIndices[overlapIndex]];
            const double megaBasinSwellMeters = 34.0 * payload.centerBasinNoise * vigor;
            const double sinuousRilleCarveMeters =
                nyquistRille > 1.0e-4 ? (-16.0 * payload.centerRilleMask * nyquistRille * vigor) : 0.0;
            const double hummockMeters =
                nyquistHummock > 1.0e-4 ? (5.5 * nyquistHummock * payload.centerHummockNoise * vigor) : 0.0;
            localCenterBaseMeters = 45.0 + megaBasinSwellMeters + sinuousRilleCarveMeters + hummockMeters;
        }
        compositeSingleBolideCrater(record, tier, vigor, tierNyquist, horizontalFilterWidthMeters,
                                    localCenterBaseMeters, frames, stateInOut);
    }
}

[[nodiscard]] inline BolideImpactPointSample evaluateBolideImpactPointPrepared(
    const core::Vector3Double& unitDirection, const WorldArchetypeContext& worldContext,
    double horizontalFilterWidthMeters, const std::array<OrogenicPlanetaryAxisFrame, 6U>& frames,
    const PreparedBolideTileCraterList& preparedList) noexcept {
    const double planetRadiusMeters =
        (std::isfinite(worldContext.planetRadiusMeters) && worldContext.planetRadiusMeters > 0.0)
            ? worldContext.planetRadiusMeters
            : defaultPlanetRadiusMeters;
    if (!preparedList.valid || preparedList.planetSeed != worldContext.planetSeed ||
        preparedList.planetRadiusMeters != planetRadiusMeters) {
        return evaluateBolideImpactPoint(unitDirection, worldContext, horizontalFilterWidthMeters, frames);
    }
    const core::Vector3Double sphereSurfaceMeters = core::scaleVector(unitDirection, planetRadiusMeters);
    const double safeFilterWidthMeters = sanitizeNonNegativeDouble(horizontalFilterWidthMeters);
    const double vigor = computeBolideImpactVigor(worldContext);
    BolideImpactPointSample sample{};
    sample.reliefMeters = evaluateBolideRegionalPlainMeters(sphereSurfaceMeters, vigor, safeFilterWidthMeters,
                                                            worldContext.planetSeed, frames);
    sample.rimReferenceElevationOffsetMeters = sample.reliefMeters;
    for (std::size_t tierIndex = 0U; tierIndex < bolideCraterTierSpecifications.size(); ++tierIndex) {
        evaluateBolideCraterTierPrepared(tierIndex, unitDirection, sphereSurfaceMeters, planetRadiusMeters, vigor,
                                         safeFilterWidthMeters, worldContext.planetSeed, frames,
                                         preparedList.tiers[tierIndex], sample);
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

} // namespace derivean::engine::terrainArchetypes::detail
