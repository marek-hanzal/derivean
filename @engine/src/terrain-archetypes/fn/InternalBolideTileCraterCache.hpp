// Cohesive owner (286 lines): Highway SIMD SoA bolide crater tile culling and spherical chord distance evaluation.
#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalBolideCraterCellHelpers.hpp"
#include "terrain-archetypes/fn/InternalBolideImpactCatalog.hpp"
#include "terrain-archetypes/fn/InternalBolideImpactField.hpp"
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

inline void prepareBolideTileCraterListInternal(const core::Vector3Double& tileCenterUnit,
                                                double tileBoundingRadiusMeters, double planetRadiusMeters,
                                                double minimumFilterWidthMeters, std::uint64_t planetSeed,
                                                const std::array<OrogenicPlanetaryAxisFrame, 6U>& frames,
                                                PreparedBolideTileCraterList& listOut) noexcept {
    listOut.valid = false;
    if (!(planetRadiusMeters > 0.0) || !(tileBoundingRadiusMeters >= 0.0) || !std::isfinite(tileBoundingRadiusMeters)) {
        return;
    }

    const core::Vector3Double safeCenterUnit = sanitizeUnitDirectionVector(tileCenterUnit);
    const core::Vector3Double centerSurfaceMeters = core::scaleVector(safeCenterUnit, planetRadiusMeters);
    const double safeMinimumFilter = sanitizeNonNegativeDouble(minimumFilterWidthMeters);
    constexpr std::int64_t maximumAxisCellSpan = 16;
    constexpr std::int64_t maximumPreparedCellCount = 512;

    listOut.planetRadiusMeters = planetRadiusMeters;
    listOut.planetSeed = planetSeed;

    for (std::size_t tierIndex = 0U; tierIndex < bolideCraterTierSpecifications.size(); ++tierIndex) {
        auto& bucket = listOut.tiers[tierIndex];
        bucket.craterCount = 0U;
        bucket.prepared = false;

        const BolideCraterTierSpecification& tier = bolideCraterTierSpecifications[tierIndex];
        const double maximumTierNyquist =
            tier.nyquistAnchorWavelengthMeters > 0.0
                ? evaluateWavelengthNyquistWeight(tier.nyquistAnchorWavelengthMeters, safeMinimumFilter)
                : 1.0;
        if (!(maximumTierNyquist > 1.0e-4)) {
            bucket.prepared = true;
            continue;
        }

        const double inverseScale = 1.0 / tier.cellScaleMeters;
        const auto minimumCellX = static_cast<std::int64_t>(std::floor(
                                      (centerSurfaceMeters.coordinateX - tileBoundingRadiusMeters) * inverseScale)) -
                                  1;
        const auto maximumCellX = static_cast<std::int64_t>(std::floor(
                                      (centerSurfaceMeters.coordinateX + tileBoundingRadiusMeters) * inverseScale)) +
                                  1;
        const auto minimumCellY = static_cast<std::int64_t>(std::floor(
                                      (centerSurfaceMeters.coordinateY - tileBoundingRadiusMeters) * inverseScale)) -
                                  1;
        const auto maximumCellY = static_cast<std::int64_t>(std::floor(
                                      (centerSurfaceMeters.coordinateY + tileBoundingRadiusMeters) * inverseScale)) +
                                  1;
        const auto minimumCellZ = static_cast<std::int64_t>(std::floor(
                                      (centerSurfaceMeters.coordinateZ - tileBoundingRadiusMeters) * inverseScale)) -
                                  1;
        const auto maximumCellZ = static_cast<std::int64_t>(std::floor(
                                      (centerSurfaceMeters.coordinateZ + tileBoundingRadiusMeters) * inverseScale)) +
                                  1;

        const std::int64_t spanX = maximumCellX - minimumCellX + 1;
        const std::int64_t spanY = maximumCellY - minimumCellY + 1;
        const std::int64_t spanZ = maximumCellZ - minimumCellZ + 1;
        if (spanX <= 0 || spanY <= 0 || spanZ <= 0 || spanX > maximumAxisCellSpan || spanY > maximumAxisCellSpan ||
            spanZ > maximumAxisCellSpan || (spanX * spanY * spanZ) > maximumPreparedCellCount) {
            continue;
        }

        const std::uint64_t tierSeed = planetSeed ^ tier.seedSalt;
        const double maximumShellBandMeters = 0.54 * tier.cellScaleMeters;
        bool overflowed = false;

        for (std::int64_t cellZ = minimumCellZ; cellZ <= maximumCellZ && !overflowed; ++cellZ) {
            for (std::int64_t cellY = minimumCellY; cellY <= maximumCellY && !overflowed; ++cellY) {
                for (std::int64_t cellX = minimumCellX; cellX <= maximumCellX; ++cellX) {
                    const SampledBolideCraterCell sampledCell =
                        trySampleBolideCraterCell(cellX, cellY, cellZ, tierIndex, tier, planetRadiusMeters, planetSeed,
                                                  tierSeed, maximumShellBandMeters);
                    if (!sampledCell.valid) {
                        continue;
                    }
                    const double influenceRadiusMeters = sampledCell.nominalRimRadiusMeters * tier.influenceMultiplier;
                    const double tileCenterDistanceMeters =
                        planetRadiusMeters *
                        core::computeVectorLength(core::subtractVectors(safeCenterUnit, sampledCell.centerUnit));
                    if (tileCenterDistanceMeters >= influenceRadiusMeters + tileBoundingRadiusMeters) {
                        continue;
                    }
                    if (bucket.craterCount >= PreparedBolideTileCraterList::maximumCratersPerTier) {
                        overflowed = true;
                        break;
                    }

                    const std::size_t slotIndex = bucket.craterCount++;
                    const double influenceChord = influenceRadiusMeters / planetRadiusMeters;
                    bucket.centerUnitX[slotIndex] = sampledCell.centerUnit.coordinateX;
                    bucket.centerUnitY[slotIndex] = sampledCell.centerUnit.coordinateY;
                    bucket.centerUnitZ[slotIndex] = sampledCell.centerUnit.coordinateZ;
                    bucket.influenceChordSquared[slotIndex] = influenceChord * influenceChord;
                    PreparedBolideTileCraterList::CraterPayload payload{
                        .nominalRimRadiusMeters = sampledCell.nominalRimRadiusMeters,
                        .craterAgeFraction = sampledCell.craterAgeFraction,
                        .coneFlankStrength = sampledCell.coneFlankStrength,
                        .craterSeed = sampledCell.craterSeed,
                    };
                    if (tier.flattenCavityAgainstParentBase) {
                        const core::Vector3Double craterSurfaceMeters =
                            core::scaleVector(sampledCell.centerUnit, planetRadiusMeters);
                        payload.centerBasinNoise = evaluateSmoothLatticeNoiseSigned(craterSurfaceMeters, 7'800.0,
                                                                                    planetSeed ^ 0x424153494E31ULL);
                        payload.centerRilleMask = evaluateHermiteSmoothStep(
                            0.72, 0.97,
                            evaluateSharpRidgedOctave(craterSurfaceMeters, frames[5U], 1'420.0, 3.4,
                                                      planetSeed ^ 0x52494C4C4531ULL));
                        payload.centerHummockNoise =
                            evaluateSmoothLatticeNoiseSigned(craterSurfaceMeters, 190.0, planetSeed ^ 0x48554D4D31ULL);
                    }
                    bucket.payloads[slotIndex] = payload;
                }
            }
        }

        if (overflowed) {
            bucket.craterCount = 0U;
            bucket.prepared = false;
        } else {
            // Pad unused SIMD tail lanes with negative threshold so unmasked vector comparisons never false-trigger.
            const std::size_t paddedEnd = std::min(PreparedBolideTileCraterList::maximumCratersPerTier,
                                                   (bucket.craterCount + 7U) & ~static_cast<std::size_t>(7U));
            for (std::size_t padIndex = bucket.craterCount; padIndex < paddedEnd; ++padIndex) {
                bucket.centerUnitX[padIndex] = 0.0;
                bucket.centerUnitY[padIndex] = 0.0;
                bucket.centerUnitZ[padIndex] = 0.0;
                bucket.influenceChordSquared[padIndex] = -1.0;
            }
            bucket.prepared = true;
        }
    }

    listOut.valid = true;
}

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

    // Google Highway 1.4.0 SIMD SoA chord culling: skips entire vector chunks with zero overlaps in ~3 cycles while
    // dispatching hits in exact ascending craterIndex order for 100% bitwise parity with scalar evaluation.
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
