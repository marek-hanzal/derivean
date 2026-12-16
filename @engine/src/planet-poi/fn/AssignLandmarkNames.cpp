#include "planet-poi/fn/AssignLandmarkNames.hpp"

#include "planet-poi/constant/LandmarkNameDictionary.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <format>
#include <numbers>
#include <numeric>
#include <string>
#include <vector>

namespace derivean::engine::planetPointOfInterest {
namespace {

[[nodiscard]] std::uint64_t mixSplitMix64(std::uint64_t value) noexcept {
    value += 0x9E3779B97F4A7C15ULL;
    value = (value ^ (value >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    value = (value ^ (value >> 27U)) * 0x94D049BB133111EBULL;
    return value ^ (value >> 31U);
}

[[nodiscard]] std::uint64_t computeLandmarkHash(std::uint64_t planetSeed, double latitudeDegrees,
                                                double longitudeDegrees, PointOfInterestCategory category) noexcept {
    constexpr double bucketWidthDegrees = 4.0;
    const auto latitudeBucket = static_cast<std::uint64_t>(std::clamp<long long>(
        static_cast<long long>(std::floor((latitudeDegrees + 90.0) / bucketWidthDegrees)), 0LL, 45LL));
    const double wrappedLongitude = std::remainder(longitudeDegrees, 360.0);
    const auto longitudeBucket = static_cast<std::uint64_t>(std::clamp<long long>(
        static_cast<long long>(std::floor((wrappedLongitude + 180.0) / bucketWidthDegrees)), 0LL, 90LL));
    std::uint64_t hash = mixSplitMix64(planetSeed ^ 0x4C414E444D41524BULL);
    hash =
        mixSplitMix64(hash ^ (latitudeBucket << 16U) ^ (longitudeBucket << 4U) ^ static_cast<std::uint64_t>(category));
    return hash;
}

[[nodiscard]] std::string composeGeographicTitle(std::string_view rootName, PointOfInterestCategory category,
                                                 const LandmarkNamingMetadata& hint, std::uint64_t suffixHash) {
    switch (category) {
    case PointOfInterestCategory::Peak: {
        if (hint.isHighestSummit && (suffixHash % 3U == 0U)) {
            return std::format("Mount {}", rootName);
        }
        if ((suffixHash % 7U) == 0U) {
            return std::format("Mount {}", rootName);
        }
        const std::string_view suffix = peakGenericSuffixes[suffixHash % peakGenericSuffixes.size()];
        return std::format("{} {}", rootName, suffix);
    }
    case PointOfInterestCategory::Basin: {
        if (hint.isRiftBasin) {
            const std::string_view suffix = riftGenericSuffixes[suffixHash % riftGenericSuffixes.size()];
            return std::format("{} {}", rootName, suffix);
        }
        const std::string_view suffix = basinGenericSuffixes[suffixHash % basinGenericSuffixes.size()];
        return std::format("{} {}", rootName, suffix);
    }
    case PointOfInterestCategory::Volcano: {
        if (hint.isActiveVolcanicVent) {
            const std::string_view suffix = eruptingVolcanoSuffixes[suffixHash % eruptingVolcanoSuffixes.size()];
            return std::format("{} {}", rootName, suffix);
        }
        const std::string_view suffix = magmaHotspotSuffixes[suffixHash % magmaHotspotSuffixes.size()];
        return std::format("{} {}", rootName, suffix);
    }
    case PointOfInterestCategory::Fault: {
        const std::string_view suffix = faultGenericSuffixes[suffixHash % faultGenericSuffixes.size()];
        return std::format("{} {}", rootName, suffix);
    }
    case PointOfInterestCategory::Anomaly: {
        if (hint.isPolarExtreme) {
            return std::format("{} Pole", rootName);
        }
        if (hint.isThermalAnomaly) {
            return std::format("{} Thermal Anomaly", rootName);
        }
        // Reserve index 3 ("Pole") for genuine polar extremes; use Shield / Craton / High elsewhere.
        const std::string_view suffix = anomalyGenericSuffixes[suffixHash % 3U];
        return std::format("{} {}", rootName, suffix);
    }
    }
    return std::string{rootName};
}

} // namespace

void assignDeterministicLandmarkNames(std::span<PlanetPointOfInterest> pointsOfInterest,
                                      std::span<const LandmarkNamingMetadata> metadata, std::uint64_t planetSeed) {
    const std::size_t count = pointsOfInterest.size();
    if (count == 0U) {
        return;
    }

    // Assign collision-free root names in deterministic geographic order so a persistent landform keeps its name.
    std::vector<std::size_t> namingOrder(count);
    std::iota(namingOrder.begin(), namingOrder.end(), 0U);
    std::ranges::sort(namingOrder, [&](std::size_t leftIndex, std::size_t rightIndex) {
        const auto& left = pointsOfInterest[leftIndex];
        const auto& right = pointsOfInterest[rightIndex];
        if (left.category != right.category) {
            return pointOfInterestCategoryPriority(left.category) < pointOfInterestCategoryPriority(right.category);
        }
        if (left.columnIndex != right.columnIndex) {
            return left.columnIndex < right.columnIndex;
        }
        return left.stableIdentifier < right.stableIdentifier;
    });

    std::array<bool, landmarkRootNames.size()> usedRootNames{};
    for (const std::size_t index : namingOrder) {
        auto& point = pointsOfInterest[index];
        const LandmarkNamingMetadata hint = index < metadata.size() ? metadata[index] : LandmarkNamingMetadata{};
        const std::uint64_t baseHash =
            computeLandmarkHash(planetSeed, point.latitudeDegrees, point.longitudeDegrees, point.category);
        std::size_t rootIndex = static_cast<std::size_t>(baseHash % landmarkRootNames.size());
        constexpr std::size_t collisionStride = 17U; // Coprime with 160 so every root slot is visited once.
        for (std::size_t probe = 0U; probe < landmarkRootNames.size(); ++probe) {
            if (!usedRootNames[rootIndex]) {
                usedRootNames[rootIndex] = true;
                break;
            }
            rootIndex = (rootIndex + collisionStride) % landmarkRootNames.size();
        }
        const std::uint64_t suffixHash = mixSplitMix64(baseHash ^ 0x535546464958ULL);
        point.title = composeGeographicTitle(landmarkRootNames[rootIndex], point.category, hint, suffixHash);
        point.isNamedLandmark = false;
    }

    // Promote only prominent, globally well-spaced features (~10-16) to on-map named atlas landmarks.
    std::vector<std::size_t> prominenceOrder(count);
    std::iota(prominenceOrder.begin(), prominenceOrder.end(), 0U);
    std::ranges::sort(prominenceOrder, [&](std::size_t leftIndex, std::size_t rightIndex) {
        const auto& left = pointsOfInterest[leftIndex];
        const auto& right = pointsOfInterest[rightIndex];
        if (left.prominenceScore != right.prominenceScore) {
            return left.prominenceScore > right.prominenceScore;
        }
        if (left.category != right.category) {
            return pointOfInterestCategoryPriority(left.category) < pointOfInterestCategoryPriority(right.category);
        }
        return left.columnIndex < right.columnIndex;
    });

    constexpr std::size_t maximumNamedLandmarks = 16U;
    const double minimumSpacingCosine = std::cos(18.0 * std::numbers::pi / 180.0);
    std::vector<core::Vector3Double> namedDirections;
    namedDirections.reserve(maximumNamedLandmarks);
    for (const std::size_t index : prominenceOrder) {
        if (namedDirections.size() >= maximumNamedLandmarks) {
            break;
        }
        auto& point = pointsOfInterest[index];
        if (!(point.prominenceScore >= 1.0)) {
            continue;
        }
        const bool tooClose = std::ranges::any_of(namedDirections, [&](const core::Vector3Double& existing) {
            return core::computeDotProduct(existing, point.unitDirection) > minimumSpacingCosine;
        });
        if (tooClose) {
            continue;
        }
        point.isNamedLandmark = true;
        namedDirections.push_back(point.unitDirection);
    }
}

} // namespace derivean::engine::planetPointOfInterest
