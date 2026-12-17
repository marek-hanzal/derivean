#pragma once

#include <algorithm>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

// Input physical state for evaluating the horizon-unified world-fixed basaltic magma-ocean crust field.
// Activates strictly where authoritative simulation/flow state is genuinely molten silicate above solidus
// with mobile depth and percolating melt fraction; returns exact zero perturbation on all cold solid rock.
struct MagmaOceanCrustQuery {
    glm::dvec3 surfaceDirectionUnit{0.0, 1.0, 0.0};
    double planetRadiusMeters = 6'371'000.0;
    double bulkTemperatureKelvin = 0.0;
    double solidusTemperatureKelvin = 1'400.0;
    double liquidusTemperatureKelvin = 2'050.0;
    double mobileDepthMeters = 0.0;
    double liquidMassFraction = 0.0;
    double meltPercolationThreshold = 0.40;
    double elapsedSeconds = 0.0;
    double filterWidthMeters = 0.25;
    std::uint64_t worldCrustSeed = 0U;
    bool assumeGlobalOceanDepthAndMelt = false;
};

struct MagmaOceanCrustSample {
    double elevationDeltaMeters = 0.0;
    float surfaceTemperatureKelvin = 0.0f;
    glm::vec3 matteAlbedoRgb{0.052f, 0.048f, 0.045f};
    float crustActivityWeight = 0.0f;
    float exposedMagmaFraction = 0.0f;
};

// Default silicate solidus/liquidus window [K] used when a static planetary chunk has no active localFlow EOS cache.
inline constexpr double defaultMagmaCrustSolidusKelvin = 1'400.0;
inline constexpr double defaultMagmaCrustLiquidusKelvin = 2'050.0;
inline constexpr double magmaCrustTemperatureGateSpanKelvin = 80.0;
inline constexpr double magmaCrustQuenchedCollarSpanKelvin = 320.0;
inline constexpr double magmaCrustMinimumDepthMeters = 0.02;
inline constexpr double magmaCrustFullDepthMeters = 0.20;

// Quantized thermal refresh period [s] for static molten chunks outside the dynamic wave patch.
inline constexpr double nearStaticMagmaCrustRefreshSeconds = 2.0;
inline constexpr double farStaticMagmaCrustRefreshSeconds = 8.0;

[[nodiscard]] inline std::uint64_t advanceMagmaCrustSplitMix64(std::uint64_t state) noexcept {
    state += 0x9E3779B97F4A7C15ULL;
    state = (state ^ (state >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    state = (state ^ (state >> 27U)) * 0x94D049BB133111EBULL;
    return state ^ (state >> 31U);
}

[[nodiscard]] inline std::uint64_t hashMagmaCrustLattice3d(std::int64_t cellX, std::int64_t cellY, std::int64_t cellZ,
                                                           std::uint64_t seed) noexcept {
    return advanceMagmaCrustSplitMix64(seed ^ (static_cast<std::uint64_t>(cellX) * 0x9E3779B97F4A7C15ULL) ^
                                       (static_cast<std::uint64_t>(cellY) * 0xBF58476D1CE4E5B9ULL) ^
                                       (static_cast<std::uint64_t>(cellZ) * 0x94D049BB133111EBULL));
}

[[nodiscard]] inline double magmaCrustHashToUnitDouble(std::uint64_t bits) noexcept {
    return static_cast<double>(bits >> 11U) * (1.0 / 9007199254740992.0);
}

[[nodiscard]] inline glm::dvec3 magmaCrustHashToSignedTriple(std::uint64_t bits) noexcept {
    constexpr double inverseChannel = 2.0 / 2097151.0;
    return {static_cast<double>(bits & 0x1FFFFFULL) * inverseChannel - 1.0,
            static_cast<double>((bits >> 21U) & 0x1FFFFFULL) * inverseChannel - 1.0,
            static_cast<double>((bits >> 42U) & 0x1FFFFFULL) * inverseChannel - 1.0};
}

[[nodiscard]] inline double magmaCrustSmoothRamp(double value, double edgeStart, double edgeEnd) noexcept {
    const double span = edgeEnd - edgeStart;
    if (!(span > 0.0)) {
        return value >= edgeEnd ? 1.0 : 0.0;
    }
    const double normalized = std::clamp((value - edgeStart) / span, 0.0, 1.0);
    return normalized * normalized * (3.0 - 2.0 * normalized);
}

[[nodiscard]] inline glm::dvec3 evaluateMagmaCrustVectorNoise3d(const glm::dvec3& point, std::uint64_t seed) noexcept {
    const glm::dvec3 floored = glm::floor(point);
    const glm::dvec3 fraction = point - floored;
    const glm::dvec3 smooth = fraction * fraction * (3.0 - 2.0 * fraction);
    const auto baseX = static_cast<std::int64_t>(floored.x);
    const auto baseY = static_cast<std::int64_t>(floored.y);
    const auto baseZ = static_cast<std::int64_t>(floored.z);
    glm::dvec3 accumulated{0.0, 0.0, 0.0};
    for (std::int64_t offsetZ = 0; offsetZ <= 1; ++offsetZ) {
        const double weightZ = offsetZ == 0 ? (1.0 - smooth.z) : smooth.z;
        for (std::int64_t offsetY = 0; offsetY <= 1; ++offsetY) {
            const double weightYZ = weightZ * (offsetY == 0 ? (1.0 - smooth.y) : smooth.y);
            for (std::int64_t offsetX = 0; offsetX <= 1; ++offsetX) {
                const double weight = weightYZ * (offsetX == 0 ? (1.0 - smooth.x) : smooth.x);
                accumulated += weight * magmaCrustHashToSignedTriple(hashMagmaCrustLattice3d(
                                            baseX + offsetX, baseY + offsetY, baseZ + offsetZ, seed));
            }
        }
    }
    return accumulated;
}

// Fast O(1) gate returning true only when a planetary or flow sample can produce nonzero basaltic crust modulation.
[[nodiscard]] inline bool canEvaluateMagmaOceanCrust(double bulkTemperatureKelvin, double solidusTemperatureKelvin,
                                                     double liquidusTemperatureKelvin, double mobileDepthMeters,
                                                     bool assumeGlobalOceanDepthAndMelt) noexcept {
    if (!(solidusTemperatureKelvin > 0.0) || !(liquidusTemperatureKelvin > solidusTemperatureKelvin)) {
        return false;
    }
    if (assumeGlobalOceanDepthAndMelt) {
        return bulkTemperatureKelvin > (solidusTemperatureKelvin - magmaCrustQuenchedCollarSpanKelvin);
    }
    return bulkTemperatureKelvin > solidusTemperatureKelvin && mobileDepthMeters > magmaCrustMinimumDepthMeters;
}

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

// Evaluates the authoritative world-fixed 3D non-periodic warped Voronoi basaltic magma-ocean crust, buckled
// pressure-ridge relief (+0.15..+0.38 m slabs vs recessed incandescent rifts), dark chilled basaltic crust albedo
// (~0.045-0.064), and staggered cyclic Rayleigh-Taylor foundering windows (Hon et al. 1994; Solomatov 2000;
// Davies et al. 2006). Strictly 0.000000 m and unmodified temperature/albedo on cold solid rock.
[[nodiscard]] MagmaOceanCrustSample evaluateMagmaOceanCrust(const MagmaOceanCrustQuery& query,
                                                            glm::vec3 baseMatteAlbedoRgb) noexcept;

} // namespace derivean::engine::surfaceExplorer
