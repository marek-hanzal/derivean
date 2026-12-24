#pragma once

#include "column-hydrosphere/constant/OceanWindWaveConstants.hpp"
#include "column-hydrosphere/fn/EvaluateJonswapSeaStateLaws.hpp"
#include "column-hydrosphere/fn/OceanWaveSpectralSynthesis.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::columnHydrosphere::detail {

inline constexpr std::size_t spectralQuadratureBandCount = 16U;
inline constexpr double longestSpectralWavelengthMeters = 256.0;
inline constexpr double shortestSpectralWavelengthMeters = 1.8;
inline constexpr double minimumSpectralDeepWavenumberRadiansPerMeter =
    (2.0 * std::numbers::pi) / longestSpectralWavelengthMeters;

inline constexpr std::size_t shallowDepthLookupIntervalCount = 256U;
inline constexpr std::size_t shallowDepthLookupKnotCount = shallowDepthLookupIntervalCount + 1U;
inline constexpr double minimumShallowLookupDepthMeters = 0.04;
inline constexpr double maximumShallowLookupDepthMeters = 500.0;

struct SpectralQuadratureGeometry {
    std::array<double, spectralQuadratureBandCount> deepWavelengthMeters{};
    std::array<double, spectralQuadratureBandCount> deepWavenumberRadiansPerMeter{};
    std::array<double, spectralQuadratureBandCount> swellPartitionWeight{};
    std::array<double, spectralQuadratureBandCount> chopPartitionWeight{};
};

[[nodiscard]] inline const SpectralQuadratureGeometry& getSpectralQuadratureGeometry() noexcept {
    static const SpectralQuadratureGeometry geometry = []() {
        SpectralQuadratureGeometry built{};
        const double naturalLogarithmRatio =
            std::log(shortestSpectralWavelengthMeters / longestSpectralWavelengthMeters);
        for (std::size_t bandIndex = 0U; bandIndex < spectralQuadratureBandCount; ++bandIndex) {
            const double fraction =
                static_cast<double>(bandIndex) / static_cast<double>(spectralQuadratureBandCount - 1U);
            const double wavelengthMeters =
                longestSpectralWavelengthMeters * std::exp(fraction * naturalLogarithmRatio);
            const double deepWavenumber = (2.0 * std::numbers::pi) / wavelengthMeters;
            const double chopWeight = evaluateOceanWaveScalePartitionWeight(1U, deepWavenumber);
            built.deepWavelengthMeters[bandIndex] = wavelengthMeters;
            built.deepWavenumberRadiansPerMeter[bandIndex] = deepWavenumber;
            built.swellPartitionWeight[bandIndex] = 1.0 - chopWeight;
            built.chopPartitionWeight[bandIndex] = chopWeight;
        }
        return built;
    }();
    return geometry;
}

struct OceanWaveBandDepthTransferRow {
    std::array<double, spectralQuadratureBandCount> swellShoalingGainSquared{};
    std::array<double, spectralQuadratureBandCount> chopShoalingGainSquared{};
    std::array<double, spectralQuadratureBandCount> wavenumberShoalingGainSquared{};
    std::array<double, spectralQuadratureBandCount> stokesShoalingGainSquared{};
};

// Process-wide immutable table of depth-dependent linear shoaling, local wavenumber, and Stokes 2nd-order factors for
// each of the 16 fixed spectral bands over 256 log-spaced depth intervals in [0.04 m, 500 m]. Because finite-depth
// dispersion k * d * tanh(k * d) = k_0 * d depends strictly on deep wavenumber k_0 and depth d, this table is
// universal across gravity, peak wave period, significant wave height, Nyquist filter width, and elapsed time.
struct UniversalOceanWaveBandDepthTable {
    std::array<double, shallowDepthLookupKnotCount> knotDepthMeters{};
    std::array<OceanWaveBandDepthTransferRow, shallowDepthLookupKnotCount> rows{};
    double naturalLogarithmMinimumDepth = 0.0;
    double inverseNaturalLogarithmDepthStep = 0.0;
};

[[nodiscard]] inline const UniversalOceanWaveBandDepthTable& getUniversalOceanWaveBandDepthTable() noexcept {
    static const UniversalOceanWaveBandDepthTable table = []() {
        UniversalOceanWaveBandDepthTable built{};
        const SpectralQuadratureGeometry& geometry = getSpectralQuadratureGeometry();
        constexpr double referenceGravityMetersPerSecondSquared = 9.80665;
        built.naturalLogarithmMinimumDepth = std::log(minimumShallowLookupDepthMeters);
        const double naturalLogarithmSpan = std::log(maximumShallowLookupDepthMeters / minimumShallowLookupDepthMeters);
        built.inverseNaturalLogarithmDepthStep =
            static_cast<double>(shallowDepthLookupIntervalCount) / naturalLogarithmSpan;
        for (std::size_t knotIndex = 0U; knotIndex < shallowDepthLookupKnotCount; ++knotIndex) {
            const double fraction =
                static_cast<double>(knotIndex) / static_cast<double>(shallowDepthLookupIntervalCount);
            const double depthMeters = minimumShallowLookupDepthMeters * std::exp(fraction * naturalLogarithmSpan);
            built.knotDepthMeters[knotIndex] = depthMeters;
            OceanWaveBandDepthTransferRow& row = built.rows[knotIndex];
            for (std::size_t bandIndex = 0U; bandIndex < spectralQuadratureBandCount; ++bandIndex) {
                const double deepWavenumber = geometry.deepWavenumberRadiansPerMeter[bandIndex];
                double localWavenumber = deepWavenumber;
                double shoalingGain = 1.0;
                double stokesFactor = 1.0;
                if (deepWavenumber * depthMeters < 12.0) {
                    const double referenceAngularFrequency =
                        std::sqrt(referenceGravityMetersPerSecondSquared * deepWavenumber);
                    localWavenumber = solveFentonMcKeeWavenumberRadiansPerMeter(referenceAngularFrequency, depthMeters,
                                                                                referenceGravityMetersPerSecondSquared);
                    evaluateShallowBandShoalingAndStokes(localWavenumber, depthMeters, shoalingGain, stokesFactor);
                }
                const double shoalingGainSquared = shoalingGain * shoalingGain;
                row.swellShoalingGainSquared[bandIndex] =
                    shoalingGainSquared * geometry.swellPartitionWeight[bandIndex];
                row.chopShoalingGainSquared[bandIndex] = shoalingGainSquared * geometry.chopPartitionWeight[bandIndex];
                row.wavenumberShoalingGainSquared[bandIndex] = shoalingGainSquared * localWavenumber;
                row.stokesShoalingGainSquared[bandIndex] = shoalingGainSquared * stokesFactor;
            }
        }
        return built;
    }();
    return table;
}

struct OceanWaveShallowTransferKnot {
    double swellShare = 0.0;
    double chopShare = 0.0;
    double wavenumberShare = 0.0;
    double stokesShare = 0.0;
    double steepnessBreakingLimitMeters = 0.0;
};

struct PreparedShallowDepthTransferTable {
    std::array<std::uint8_t, shallowDepthLookupKnotCount> populatedKnots{};
    std::array<OceanWaveShallowTransferKnot, shallowDepthLookupKnotCount> knots{};
};

inline void ensureShallowTransferKnotPopulated(PreparedShallowDepthTransferTable& table,
                                               const std::array<double, spectralQuadratureBandCount>& filteredBandShare,
                                               std::size_t knotIndex) noexcept {
    if (table.populatedKnots[knotIndex] != 0U) {
        return;
    }
    const UniversalOceanWaveBandDepthTable& universal = getUniversalOceanWaveBandDepthTable();
    const OceanWaveBandDepthTransferRow& row = universal.rows[knotIndex];
    double swellShare = 0.0;
    double chopShare = 0.0;
    double wavenumberShare = 0.0;
    double stokesShare = 0.0;
    for (std::size_t bandIndex = 0U; bandIndex < spectralQuadratureBandCount; ++bandIndex) {
        const double bandShare = filteredBandShare[bandIndex];
        if (!(bandShare > 1.0e-12)) {
            continue;
        }
        swellShare += bandShare * row.swellShoalingGainSquared[bandIndex];
        chopShare += bandShare * row.chopShoalingGainSquared[bandIndex];
        wavenumberShare += bandShare * row.wavenumberShoalingGainSquared[bandIndex];
        stokesShare += bandShare * row.stokesShoalingGainSquared[bandIndex];
    }
    const double totalShare = swellShare + chopShare;
    double steepnessBreakingLimitMeters = 0.0;
    if (totalShare > 1.0e-18) {
        const double meanLocalWavenumber = wavenumberShare / totalShare;
        if (meanLocalWavenumber > 1.0e-12) {
            const double wavelengthMeters = (2.0 * std::numbers::pi) / meanLocalWavenumber;
            steepnessBreakingLimitMeters = micheSteepnessBreakingCoefficient * wavelengthMeters *
                                           std::tanh(meanLocalWavenumber * universal.knotDepthMeters[knotIndex]);
        }
    }
    table.knots[knotIndex] = OceanWaveShallowTransferKnot{
        .swellShare = swellShare,
        .chopShare = chopShare,
        .wavenumberShare = wavenumberShare,
        .stokesShare = stokesShare,
        .steepnessBreakingLimitMeters = steepnessBreakingLimitMeters,
    };
    table.populatedKnots[knotIndex] = 1U;
}

[[nodiscard]] inline OceanWaveShallowTransferKnot interpolateShallowTransferFromLookupTable(
    PreparedShallowDepthTransferTable& table, const std::array<double, spectralQuadratureBandCount>& filteredBandShare,
    double depthMeters) noexcept {
    const UniversalOceanWaveBandDepthTable& universal = getUniversalOceanWaveBandDepthTable();
    const double continuousIndex =
        (std::log(depthMeters) - universal.naturalLogarithmMinimumDepth) * universal.inverseNaturalLogarithmDepthStep;
    const double clampedIndex = std::clamp(continuousIndex, 0.0, static_cast<double>(shallowDepthLookupIntervalCount));
    const std::size_t lowerKnot =
        std::min(static_cast<std::size_t>(clampedIndex), shallowDepthLookupIntervalCount - 1U);
    const std::size_t upperKnot = lowerKnot + 1U;
    const double interpolationWeight = clampedIndex - static_cast<double>(lowerKnot);

    ensureShallowTransferKnotPopulated(table, filteredBandShare, lowerKnot);
    ensureShallowTransferKnotPopulated(table, filteredBandShare, upperKnot);
    const OceanWaveShallowTransferKnot& lower = table.knots[lowerKnot];
    const OceanWaveShallowTransferKnot& upper = table.knots[upperKnot];
    return OceanWaveShallowTransferKnot{
        .swellShare = lower.swellShare + interpolationWeight * (upper.swellShare - lower.swellShare),
        .chopShare = lower.chopShare + interpolationWeight * (upper.chopShare - lower.chopShare),
        .wavenumberShare =
            lower.wavenumberShare + interpolationWeight * (upper.wavenumberShare - lower.wavenumberShare),
        .stokesShare = lower.stokesShare + interpolationWeight * (upper.stokesShare - lower.stokesShare),
        .steepnessBreakingLimitMeters =
            lower.steepnessBreakingLimitMeters +
            interpolationWeight * (upper.steepnessBreakingLimitMeters - lower.steepnessBreakingLimitMeters),
    };
}

} // namespace derivean::simulation::columnHydrosphere::detail
