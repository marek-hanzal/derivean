#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalBolideCraterCellHelpers.hpp"
#include "terrain-archetypes/fn/InternalBolideImpactCatalog.hpp"
#include "terrain-archetypes/fn/InternalOrogenicPlanetaryBasis.hpp"
#include "terrain-archetypes/schema/PreparedBolideTileCraterList.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::terrainArchetypes::detail {

// Tile-scoped spherical-shell crater cell gathering and SoA payload preparation with SIMD tail padding.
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

} // namespace derivean::engine::terrainArchetypes::detail
