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
    bool hasNearbyMoltenFluid = false;
    bool photometricAreaAverageOnly = false;
};

struct MagmaOceanCrustSample {
    double elevationDeltaMeters = 0.0;
    float surfaceTemperatureKelvin = 0.0f;
    glm::vec3 matteAlbedoRgb{0.052f, 0.048f, 0.045f};
    float crustActivityWeight = 0.0f;
    float exposedMagmaFraction = 0.0f;
};

// Default silicate solidus/liquidus window [K] used when a static planetary chunk has no active localFlow EOS cache.
// Silicate solidus floor (800 K) strictly excludes volatile liquids (e.g., 290 K liquid water oceans, T_melt = 273 K)
// from ever activating incandescent basaltic magma-ocean crust rafts.
inline constexpr double minimumSilicateMagmaSolidusKelvin = 800.0;
inline constexpr double exposedMagmaSkinRampStartKelvin = minimumSilicateMagmaSolidusKelvin;
inline constexpr double exposedMagmaSkinRampFullKelvin = 1'050.0;
inline constexpr double defaultMagmaCrustSolidusKelvin = 1'400.0;
inline constexpr double defaultMagmaCrustLiquidusKelvin = 2'050.0;
inline constexpr double magmaCrustTemperatureGateSpanKelvin = 80.0;
inline constexpr double magmaCrustQuenchedCollarSpanKelvin = 320.0;
inline constexpr double magmaCrustMinimumDepthMeters = 0.02;
inline constexpr double magmaCrustFullDepthMeters = 0.20;
inline constexpr double exposedMagmaPercolationRampWidth = 0.10;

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

[[nodiscard]] inline glm::vec3 magmaCrustHashToSignedTripleFloat(std::uint64_t bits) noexcept {
    constexpr float inverseChannel = 2.0f / 2097151.0f;
    return {static_cast<float>(bits & 0x1FFFFFULL) * inverseChannel - 1.0f,
            static_cast<float>((bits >> 21U) & 0x1FFFFFULL) * inverseChannel - 1.0f,
            static_cast<float>((bits >> 42U) & 0x1FFFFFULL) * inverseChannel - 1.0f};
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
    const glm::vec3 fraction = glm::vec3(point - floored);
    const glm::vec3 smooth = fraction * fraction * (3.0f - 2.0f * fraction);
    const auto baseX = static_cast<std::int64_t>(floored.x);
    const auto baseY = static_cast<std::int64_t>(floored.y);
    const auto baseZ = static_cast<std::int64_t>(floored.z);
    const auto sampleCorner = [&](std::int64_t offsetX, std::int64_t offsetY, std::int64_t offsetZ) noexcept {
        return magmaCrustHashToSignedTripleFloat(
            hashMagmaCrustLattice3d(baseX + offsetX, baseY + offsetY, baseZ + offsetZ, seed));
    };
    const glm::vec3 corner00 = glm::mix(sampleCorner(0, 0, 0), sampleCorner(1, 0, 0), smooth.x);
    const glm::vec3 corner10 = glm::mix(sampleCorner(0, 1, 0), sampleCorner(1, 1, 0), smooth.x);
    const glm::vec3 corner01 = glm::mix(sampleCorner(0, 0, 1), sampleCorner(1, 0, 1), smooth.x);
    const glm::vec3 corner11 = glm::mix(sampleCorner(0, 1, 1), sampleCorner(1, 1, 1), smooth.x);
    const glm::vec3 blended =
        glm::mix(glm::mix(corner00, corner10, smooth.y), glm::mix(corner01, corner11, smooth.y), smooth.z);
    return glm::dvec3(blended);
}

// Recovers the authoritative molten silicate bulk temperature [K] for planetary samples whose 10 mm convective skin
// has cooled modestly below solidus above a genuinely molten column exceeding the percolation threshold. Uses smooth
// C^1 cubic Hermite ramps across skin temperature [800 K, 1,050 K], mobile depth [0.02 m, 0.20 m], and liquid mass
// fraction [meltPercolationThreshold, min(1.0, meltPercolationThreshold + 0.10)] so cooling shorelines never pop
// discontinuously across 0.40 melt or 0.02 m depth, exposed Step-0 magma skins (>= 1,050 K, depth >= 0.20 m, melt >=
// 0.50) receive full molten bulk recovery, and cold solid rock or cold caps over deep partial melt (<= 800 K, e.g.
// 268 K granite cap), sub-percolation mush, and non-silicate liquids remain identically untouched (0.0 delta).
[[nodiscard]] inline double resolveAuthoritativeMoltenBulkTemperatureKelvin(
    double surfaceTemperatureKelvin, double solidusTemperatureKelvin, double liquidusTemperatureKelvin,
    double mobileDepthMeters, double liquidMassFraction, double meltPercolationThreshold) noexcept {
    if (!(surfaceTemperatureKelvin > exposedMagmaSkinRampStartKelvin) ||
        !(solidusTemperatureKelvin >= minimumSilicateMagmaSolidusKelvin) ||
        !(liquidusTemperatureKelvin > solidusTemperatureKelvin) ||
        !(mobileDepthMeters > magmaCrustMinimumDepthMeters) || !(liquidMassFraction > meltPercolationThreshold)) {
        return surfaceTemperatureKelvin;
    }
    const double clampedLiquidFraction = std::clamp(liquidMassFraction, 0.0, 1.0);
    const double inferredBulkTemperatureKelvin =
        solidusTemperatureKelvin + clampedLiquidFraction * (liquidusTemperatureKelvin - solidusTemperatureKelvin);
    const double moltenBulkTemperatureKelvin = std::max(surfaceTemperatureKelvin, inferredBulkTemperatureKelvin);
    const double exposedSkinRampWeight =
        magmaCrustSmoothRamp(surfaceTemperatureKelvin, exposedMagmaSkinRampStartKelvin, exposedMagmaSkinRampFullKelvin);
    const double depthRampWeight =
        magmaCrustSmoothRamp(mobileDepthMeters, magmaCrustMinimumDepthMeters, magmaCrustFullDepthMeters);
    const double percolationRampEnd = std::min(1.0, meltPercolationThreshold + exposedMagmaPercolationRampWidth);
    const double percolationRampWeight =
        percolationRampEnd > meltPercolationThreshold
            ? magmaCrustSmoothRamp(clampedLiquidFraction, meltPercolationThreshold, percolationRampEnd)
            : 1.0;
    const double recoveryBlendWeight = exposedSkinRampWeight * depthRampWeight * percolationRampWeight;
    if (!(recoveryBlendWeight > 0.0)) {
        return surfaceTemperatureKelvin;
    }
    if (recoveryBlendWeight >= 1.0) {
        return moltenBulkTemperatureKelvin;
    }
    return surfaceTemperatureKelvin + recoveryBlendWeight * (moltenBulkTemperatureKelvin - surfaceTemperatureKelvin);
}

// Fast O(1) gate returning true only when a planetary or flow sample represents genuinely molten silicate rock above
// the silicate solidus floor (strictly false for volatile water/ice oceans and cold solid rock).
[[nodiscard]] inline bool canEvaluateMagmaOceanCrust(double bulkTemperatureKelvin, double solidusTemperatureKelvin,
                                                     double liquidusTemperatureKelvin, double mobileDepthMeters,
                                                     bool hasNearbyMoltenFluid) noexcept {
    if (!(solidusTemperatureKelvin >= minimumSilicateMagmaSolidusKelvin) ||
        !(liquidusTemperatureKelvin > solidusTemperatureKelvin)) {
        return false;
    }
    if (bulkTemperatureKelvin > solidusTemperatureKelvin && mobileDepthMeters > magmaCrustMinimumDepthMeters) {
        return true;
    }
    const double minimumQuenchedCollarKelvin =
        std::max(minimumSilicateMagmaSolidusKelvin - magmaCrustQuenchedCollarSpanKelvin,
                 solidusTemperatureKelvin - magmaCrustQuenchedCollarSpanKelvin);
    return hasNearbyMoltenFluid && bulkTemperatureKelvin > minimumQuenchedCollarKelvin;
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
