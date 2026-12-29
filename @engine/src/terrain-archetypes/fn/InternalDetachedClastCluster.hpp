#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalDetachedClastProfiles.hpp"
#include "terrain-archetypes/fn/InternalMicroClutterLattice.hpp"
#include "terrain-archetypes/fn/InternalMicroClutterVolumeStackBridge.hpp"
#include "terrain-archetypes/schema/ArchetypeInstanceRecord.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

inline constexpr std::uint64_t clastSurvivalHashSalt = 0x434C415354535552ULL;
inline constexpr std::size_t maximumClastClusterMembers = 10U;

struct ClastClusterMemberCandidate {
    core::Vector3Double unitDirection{0.0, 1.0, 0.0};
    double scaleMeters = 0.5;
    std::uint64_t memberSeed = 0U;
};

// Generates a zero-allocation clustered power-law rock group (1 hero parent boulder 1.2..2.2 m + 3..5 medium satellite
// rocks 0.45..0.90 m scattered 2..6 m downhill + 2..4 small angular shards 0.18..0.38 m) leaving genuine open empty
// gaps between sparse anchors (Turcotte 1986 fragmentation power law; Selby 1993 talus sorting; docs/credits.md).
[[nodiscard]] inline std::size_t generateDetachedClastPowerLawCluster(
    const PlanetFixedLatticeCandidate& anchor, const core::Vector3Double& terrainNormalUnit, double planetRadiusMeters,
    const DetachedClastCandidateProfile& profile, const MicroClutterGeologicalDrive& geologicalDrive,
    double visibilityWeight, std::array<ClastClusterMemberCandidate, maximumClastClusterMembers>& membersOut) noexcept {
    if (profile.categoryCode == 0U || !(profile.densityWeight > 0.0) || !(visibilityWeight > 0.0)) {
        return 0U;
    }
    const double anchorVisibility = std::sqrt(std::clamp(visibilityWeight, 0.0, 1.0));
    const double baseNucleationGain = (profile.categoryCode == microClutterCategoryAngularTalusBlock ||
                                       profile.categoryCode == microClutterCategoryRoundedRiverBoulder)
                                          ? (0.42 + 0.18 * geologicalDrive.fractureProximity)
                                          : 0.58;
    const double sparseClusterProbability = std::clamp((anchorVisibility * profile.densityWeight * baseNucleationGain) /
                                                           std::max(anchor.dominantAxisCosine, 0.577),
                                                       0.0, 0.62);
    const double survivalRoll = evaluateStratifiedCellSurvivalRoll(
        anchor.horizontalCell, anchor.verticalCell, mixSplitMix64Bits(anchor.cellSeed ^ clastSurvivalHashSalt));
    if (!(survivalRoll < sparseClusterProbability)) {
        return 0U;
    }

    core::Vector3Double eastTangent{};
    core::Vector3Double northTangent{};
    core::computeLocalEastNorthTangents(anchor.unitDirection, eastTangent, northTangent);
    const core::Vector3Double rawDownhill = core::subtractVectors(
        terrainNormalUnit,
        core::scaleVector(anchor.unitDirection, core::computeDotProduct(terrainNormalUnit, anchor.unitDirection)));
    const double rawDownhillLength = core::computeVectorLength(rawDownhill);
    const double fallbackAzimuth =
        2.0 * std::numbers::pi * convertBitsToUnitDouble(mixSplitMix64Bits(anchor.cellSeed ^ 0x444F574E4831ULL));
    const core::Vector3Double downhillTangent =
        rawDownhillLength > 0.06 ? core::scaleVector(rawDownhill, 1.0 / rawDownhillLength)
                                 : core::addVectors(core::scaleVector(eastTangent, std::cos(fallbackAzimuth)),
                                                    core::scaleVector(northTangent, std::sin(fallbackAzimuth)));
    const core::Vector3Double crossTangent =
        sanitizeUnitDirectionVector(core::computeCrossProduct(anchor.unitDirection, downhillTangent));
    const double inverseRadius = 1.0 / std::max(planetRadiusMeters, 1.0);

    const bool isFullPowerLawBoulder = profile.categoryCode == microClutterCategoryAngularTalusBlock ||
                                       profile.categoryCode == microClutterCategoryRoundedRiverBoulder;
    const double parentMinimumScale =
        profile.categoryCode == microClutterCategoryAngularTalusBlock
            ? 1.20
            : (profile.categoryCode == microClutterCategoryRoundedRiverBoulder ? 0.85 : 0.45);
    const double parentMaximumScale =
        std::min(profile.maximumScaleMeters,
                 profile.categoryCode == microClutterCategoryAngularTalusBlock
                     ? (1.75 + 0.45 * std::max(geologicalDrive.fractureProximity, geologicalDrive.talusCoverWeight))
                     : profile.maximumScaleMeters);
    const std::uint64_t parentSeed = mixSplitMix64Bits(anchor.cellSeed ^ 0x434C50415230ULL);
    std::size_t memberCount = 0U;
    membersOut[memberCount++] = ClastClusterMemberCandidate{
        .unitDirection = anchor.unitDirection,
        .scaleMeters = std::clamp(std::lerp(parentMinimumScale, std::max(parentMinimumScale, parentMaximumScale),
                                            convertBitsToUnitDouble(parentSeed)),
                                  profile.minimumScaleMeters, profile.maximumScaleMeters),
        .memberSeed = parentSeed,
    };

    const std::uint64_t countHash = mixSplitMix64Bits(anchor.cellSeed ^ 0x434C434E5431ULL);
    const std::size_t fractureBonus = geologicalDrive.fractureProximity > 0.35 ? 1U : 0U;
    const std::size_t fullMediumCount = isFullPowerLawBoulder
                                            ? (3U + static_cast<std::size_t>((countHash + fractureBonus) % 3U))
                                            : (1U + static_cast<std::size_t>(countHash % 2U));
    const std::size_t fullShardCount =
        isFullPowerLawBoulder ? (2U + static_cast<std::size_t>((countHash >> 8U) % 3U)) : 1U;
    const std::size_t mediumCount =
        static_cast<std::size_t>(std::round(static_cast<double>(fullMediumCount) * visibilityWeight));
    const std::size_t shardCount =
        static_cast<std::size_t>(std::round(static_cast<double>(fullShardCount) * visibilityWeight));
    const std::size_t totalMembers = std::min(maximumClastClusterMembers, 1U + mediumCount + shardCount);

    for (std::size_t memberIndex = 1U; memberIndex < totalMembers; ++memberIndex) {
        const bool isMediumSatellite = memberIndex <= mediumCount;
        const std::uint64_t memberSeed = mixSplitMix64Bits(
            anchor.cellSeed ^ (0x434C4D454D30ULL + static_cast<std::uint64_t>(memberIndex) * 0x9E3779B97F4A7C15ULL));
        const double radiusUnit = convertBitsToUnitDouble(mixSplitMix64Bits(memberSeed ^ 0x1111111111111111ULL));
        const double angleUnit = convertBitsToUnitDouble(mixSplitMix64Bits(memberSeed ^ 0x2222222222222222ULL));
        const double scaleUnit = convertBitsToUnitDouble(mixSplitMix64Bits(memberSeed ^ 0x3333333333333333ULL));
        const double distanceMeters =
            isMediumSatellite ? std::lerp(2.0, 5.8, radiusUnit) : std::lerp(0.95, 5.2, radiusUnit);
        const double fanAngleRadians = (angleUnit - 0.5) * 2.55;
        const double alongMeters = distanceMeters * (0.35 + 0.65 * std::cos(fanAngleRadians));
        const double crossMeters = distanceMeters * std::sin(fanAngleRadians);
        const core::Vector3Double memberDirection = sanitizeUnitDirectionVector(core::addVectors(
            anchor.unitDirection, core::addVectors(core::scaleVector(downhillTangent, alongMeters * inverseRadius),
                                                   core::scaleVector(crossTangent, crossMeters * inverseRadius))));
        const double minimumScale = isMediumSatellite ? 0.45 : 0.18;
        const double maximumScale = isMediumSatellite ? std::min(0.90, profile.maximumScaleMeters) : 0.38;
        membersOut[memberCount++] = ClastClusterMemberCandidate{
            .unitDirection = memberDirection,
            .scaleMeters = std::clamp(std::lerp(minimumScale, std::max(minimumScale, maximumScale), scaleUnit),
                                      profile.minimumScaleMeters, profile.maximumScaleMeters),
            .memberSeed = memberSeed,
        };
    }
    return memberCount;
}

[[nodiscard]] inline ArchetypeInstanceRecord buildDetachedClastMemberRecord(
    const ClastClusterMemberCandidate& member, const core::Vector3Double& surfacePositionMeters,
    const core::Vector3Double& terrainNormalUnit, const WorldArchetypeContext& worldContext,
    const DetachedClastCandidateProfile& profile) noexcept {
    const double yawRadians =
        2.0 * std::numbers::pi * convertBitsToUnitDouble(mixSplitMix64Bits(member.memberSeed ^ 0x4444444444444444ULL));
    const float grainMultiplier = static_cast<float>(
        0.88 + 0.24 * convertBitsToUnitDouble(mixSplitMix64Bits(member.memberSeed ^ 0x5555555555555555ULL)));
    const float roughnessDelta = static_cast<float>(
        -0.05 + 0.10 * convertBitsToUnitDouble(mixSplitMix64Bits(member.memberSeed ^ 0x6666666666666666ULL)));
    const double slopeGradient =
        computeTerrainSlopeGradient(terrainNormalUnit, member.unitDirection, worldContext.localSlopeGradient);
    const double embedMeters =
        member.scaleMeters * (profile.seatingEmbedFraction + 0.16 * std::clamp(slopeGradient, 0.0, 1.0));
    return ArchetypeInstanceRecord{
        .positionMeters =
            core::subtractVectors(surfacePositionMeters, core::scaleVector(member.unitDirection, embedMeters)),
        .normalUnit = sanitizeUnitDirectionVector(
            core::addVectors(core::scaleVector(member.unitDirection, 1.0 - profile.normalAlignmentFraction),
                             core::scaleVector(terrainNormalUnit, profile.normalAlignmentFraction))),
        .scaleMeters = static_cast<float>(member.scaleMeters),
        .yawRadians = static_cast<float>(yawRadians),
        .categoryCode = profile.categoryCode,
        .linearAlbedoRgb = sanitizeLinearAlbedoRgb(profile.linearAlbedoRgb * grainMultiplier),
        .roughness = std::clamp(profile.roughness + roughnessDelta, profile.minimumRoughness, profile.maximumRoughness),
        .temperatureKelvin = profile.temperatureKelvin,
        .deterministicSeed = member.memberSeed,
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
