#pragma once

#include "column-hydrosphere/fn/OceanWaveFourierTransform.hpp"
#include "column-hydrosphere/fn/OceanWaveStereographicCharts.hpp"
#include "math/fn/Smoothstep.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::columnHydrosphere::detail {

// Two incommensurate physical patch lengths (ratio 256 / 41.3 ~= 6.20) prevent visual tiling across open oceans:
// scale 0 resolves swell & primary wind-sea (22 m .. 256 m), scale 1 resolves short wind chop (1.3 m .. 36 m).
inline constexpr std::array<double, oceanWaveScaleCount> oceanWavePatchLengthsMeters{256.0, 41.3};
inline constexpr double oceanWaveCrossoverLowerWavenumber = (2.0 * std::numbers::pi) / 36.0;
inline constexpr double oceanWaveCrossoverUpperWavenumber = (2.0 * std::numbers::pi) / 22.0;

// Smooth crossover partition w_0(k) + w_1(k) == 1 separating swell (scale 0) from short wind chop (scale 1).
[[nodiscard]] inline double evaluateOceanWaveScalePartitionWeight(std::size_t scaleIndex,
                                                                  double deepWavenumberRadiansPerMeter) noexcept {
    const double shortChopWeight = math::evaluateSmoothStep(
        oceanWaveCrossoverLowerWavenumber, oceanWaveCrossoverUpperWavenumber, deepWavenumberRadiansPerMeter);
    return scaleIndex == 0U ? (1.0 - shortChopWeight) : shortChopWeight;
}

// Hasselmann, Dunckel & Ewing (1980) JPO 10(8) 1264-1280 Eq. 5.1 frequency-dependent directional spreading exponent
// s(omega) (high-frequency exponent mu = -2.33 at JONSWAP mean inverse wave age U_10/c_p = 1.17), clamped to
// [1.5, 16.0] so peak swells form long directional crests while short wind chop spreads broadly.
[[nodiscard]] double evaluateHasselmannDirectionalSpreadingExponent(double frequencyRatio) noexcept;

// Exact analytical normalization C(s) = Gamma(s + 1) / (2 * sqrt(pi) * Gamma(s + 0.5)) so int cos^(2s)(theta/2) = 1.
[[nodiscard]] double evaluateCosineSpreadingNormalization(double spreadingExponent) noexcept;

struct OceanWaveTwoScaleAnalyticSample {
    double swellElevationNormalized = 0.0;
    double swellHilbertNormalized = 0.0;
    double chopElevationNormalized = 0.0;
    double chopHilbertNormalized = 0.0;
};

struct OceanWaveTwoScaleBlendedGrids {
    std::array<OceanWaveComplexGrid, oceanWaveScaleCount> spatialAnalyticGrids{};
    std::array<bool, oceanWaveScaleCount> scalePopulated{};
};

struct OceanWaveThreadLocalWorkspace;

[[nodiscard]] OceanWaveThreadLocalWorkspace& acquireThreadLocalOceanWaveWorkspace() noexcept;

// Evaluates deterministic, thread-local-cached two-scale two-dimensional directional JONSWAP IFFT fields (unit variance
// per scale, exact zero mean, exact analytic Hilbert conjugate) blended smoothly across active stereographic cube faces
// and quantized wind-angle / peak-wavenumber bins with zero phase tearing.
[[nodiscard]] OceanWaveTwoScaleAnalyticSample evaluateTwoScaleDirectionalOceanWaveField(
    OceanWaveThreadLocalWorkspace& workspace, std::uint64_t planetSeed, const OceanWaveCubeFaceEvaluationSet& faceSet,
    double peakWavenumberRadiansPerMeter, double scaledElapsedTimeRootMeters, bool sampleSwellScale,
    bool sampleChopScale) noexcept;

// Synthesizes the bin-blended 64x64 complex analytic wave grids for a single stereographic cube face using the exact
// same seed basis, patch cache, and smooth peak-wavenumber / wind-angle bin blending as pointwise evaluation.
void synthesizeBlendedOceanWaveFaceGrids(OceanWaveThreadLocalWorkspace& workspace, std::uint64_t planetSeed,
                                         std::uint8_t faceIndex, double windAngleRadians,
                                         double peakWavenumberRadiansPerMeter, double scaledElapsedTimeRootMeters,
                                         bool includeSwellScale, bool includeChopScale,
                                         OceanWaveTwoScaleBlendedGrids& gridsOut) noexcept;

} // namespace derivean::simulation::columnHydrosphere::detail
