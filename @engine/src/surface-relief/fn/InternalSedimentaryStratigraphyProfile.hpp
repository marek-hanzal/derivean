#pragma once

#include "surface-relief/schema/SurfaceProcessPointSample.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::engine::surfaceExplorer {

namespace stratigraphy {

inline constexpr double supergroupStratigraphyWavelengthMeters = 180.0;
inline constexpr double majorFormationStratigraphyWavelengthMeters = 62.0;
inline constexpr double minorLedgeStratigraphyWavelengthMeters = 17.0;
inline constexpr std::uint64_t stratigraphySupergroupSeedSalt = 0x4A19C3E7B5D20111ULL;
inline constexpr std::uint64_t stratigraphyMajorSeedSalt = 0x8F2B6D14E39A0222ULL;
inline constexpr std::uint64_t stratigraphyMinorSeedSalt = 0xC5E17A89043F0333ULL;

} // namespace stratigraphy

namespace detail::stratigraphy {

// Lithology-derived sedimentary stratigraphy composition context shared across regional erodibility and volumetric
// cliff strata sculpting (docs/credits.md).
struct SedimentaryStratigraphyContext {
    double sedimentaryCoverThicknessMeters = 0.0;
    double lithifiedSedimentThicknessMeters = 0.0;
    double sedimentLithificationFraction = 0.0;
    double sandstoneShare = 0.0;
    double carbonateShare = 0.0;
    double shaleShare = 0.0;
    double sedimentaryStratigraphyWeight = 0.0;
};

[[nodiscard]] inline SedimentaryStratigraphyContext buildSedimentaryStratigraphyContext(
    const SurfaceProcessPointSample& process) noexcept {
    SedimentaryStratigraphyContext context{};
    const double coarseMeters = std::max(0.0, static_cast<double>(process.coarseSiliciclasticThicknessMeters));
    const double fineMeters = std::max(0.0, static_cast<double>(process.fineSiliciclasticThicknessMeters));
    const double carbonateMeters = std::max(0.0, static_cast<double>(process.carbonateThicknessMeters));
    const double coverMeters = coarseMeters + fineMeters + carbonateMeters;
    const double lithification = std::clamp<double>(process.sedimentLithificationFraction, 0.0, 1.0);
    context.sedimentaryCoverThicknessMeters = coverMeters;
    context.sedimentLithificationFraction = lithification;
    context.lithifiedSedimentThicknessMeters = coverMeters * lithification;
    if (coverMeters > 1.0e-3) {
        const double inverseCover = 1.0 / coverMeters;
        context.sandstoneShare = coarseMeters * inverseCover;
        context.shaleShare = fineMeters * inverseCover;
        context.carbonateShare = carbonateMeters * inverseCover;
    }
    const double clampedCover = std::clamp((coverMeters - 25.0) / (220.0 - 25.0), 0.0, 1.0);
    const double coverWeight = clampedCover * clampedCover * (3.0 - 2.0 * clampedCover);
    context.sedimentaryStratigraphyWeight = coverWeight * (0.25 + 0.75 * lithification);
    return context;
}

[[nodiscard]] inline double hashStratigraphicLayerValue(std::int64_t layerIndex, std::uint64_t seed) noexcept {
    std::uint64_t mixed = (static_cast<std::uint64_t>(layerIndex) * 0x9E3779B97F4A7C15ULL) ^ seed;
    mixed = (mixed ^ (mixed >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    mixed = (mixed ^ (mixed >> 27U)) * 0x94D049BB133111EBULL;
    mixed ^= mixed >> 31U;
    return static_cast<double>(mixed >> 11U) * (2.0 / 9007199254740992.0) - 1.0;
}

} // namespace detail::stratigraphy
} // namespace derivean::engine::surfaceExplorer
