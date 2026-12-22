#pragma once

#include <array>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer::detail {

struct MagmaCrustScaleDescriptor {
    double cellSizeMeters;
    double baseRiftHalfWidthMeters;
    double cyclePeriodSeconds;
    double reliefAmplitudeMeters;
    double minimumVisibleFilterMeters;
    double riftCombineWeight;
    double founderingAndAgeWeight;
    double reliefCombineWeight;
    std::uint64_t seedSalt;
};

struct MagmaCrustVoronoiPlateHit {
    double edgeDistanceMeters;
    double platePhaseUnit;
    double platePeriodJitter;
    double plateThicknessBias;
    double widthModulation;
    double surfaceRoughness;
};

struct MagmaCrustScaleEvaluation {
    double riftFactor;
    double founderingHotFraction;
    double slabCrustAgeUnit;
    double elevationDeltaMeters;
    double detailVisibility;
};

inline constexpr std::array<MagmaCrustScaleDescriptor, 4U> magmaCrustScaleCascade{{
    {10.5, 0.22, 44.0, 0.16, 0.0, 0.82, 0.35, 1.0, 0x33F1A2B4C5D6E701ULL},
    {25.0, 0.56, 62.0, 0.34, 0.0, 1.00, 1.00, 1.0, 0x1A2B3C4D5E6F7081ULL},
    {150.0, 3.20, 175.0, 0.34, 1.6, 1.00, 1.00, 0.60, 0x9E8D7C6B5A493827ULL},
    {1'150.0, 22.0, 480.0, 0.26, 20.0, 1.00, 1.00, 0.30, 0x55AA33CC11EE7799ULL},
}};

[[nodiscard]] MagmaCrustVoronoiPlateHit evaluateVoronoiPlate3d(const glm::dvec3& worldMeters, double cellSizeMeters,
                                                               std::uint64_t seed) noexcept;

[[nodiscard]] MagmaCrustScaleEvaluation evaluateSingleCrustScale(const glm::dvec3& worldMeters,
                                                                 const MagmaCrustScaleDescriptor& descriptor,
                                                                 double superheatFraction, double elapsedSeconds,
                                                                 double filterWidthMeters,
                                                                 std::uint64_t baseSeed) noexcept;

} // namespace derivean::engine::surfaceExplorer::detail
