#pragma once

#include "column-hydrosphere/constant/OceanWindWaveConstants.hpp"
#include "column-hydrosphere/fn/EvaluateJonswapSeaStateLaws.hpp"
#include "column-hydrosphere/fn/OceanWaveFourierTransform.hpp"
#include "column-hydrosphere/fn/OceanWavePatchCacheInternal.hpp"
#include "column-hydrosphere/fn/OceanWaveSpectralBasis.hpp"
#include "column-hydrosphere/fn/OceanWaveSpectralSynthesis.hpp"
#include "math/fn/Smoothstep.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <span>
#include <vector>

namespace derivean::simulation::columnHydrosphere::detail {

inline constexpr double hasselmannBreakpointRatio = 1.05;
inline constexpr double minimumSpreadingExponent = 1.5;
inline constexpr double maximumSpreadingExponent = 16.0;

[[nodiscard]] inline double computeHasselmannDirectionalSpreadingExponent(double frequencyRatio) noexcept {
    if (!std::isfinite(frequencyRatio) || !(frequencyRatio > 0.0)) {
        return minimumSpreadingExponent;
    }
    const double rawExponent = frequencyRatio < hasselmannBreakpointRatio ? (6.97 * std::pow(frequencyRatio, 4.06))
                                                                          : (9.77 * std::pow(frequencyRatio, -2.33));
    return std::clamp(rawExponent, minimumSpreadingExponent, maximumSpreadingExponent);
}

[[nodiscard]] inline double computeCosineSpreadingNormalization(double spreadingExponent) noexcept {
    constexpr double inverseTwoRootPi = 0.28209479177387814; // 1 / (2 * sqrt(pi))
    const double clampedExponent = std::clamp(spreadingExponent, 0.5, 32.0);
    return inverseTwoRootPi * std::exp(std::lgamma(clampedExponent + 1.0) - std::lgamma(clampedExponent + 0.5));
}

// Precomputes the time-independent forward-hemisphere modal amplitudes and Parseval normalization factor for a single
// scale and quantized (peakWavenumberBin, windAngleBin, faceIndex) tile so per-tick time evolution skips pow/lgamma/exp
// while remaining bitwise identical to full-spectrum synthesis.
inline void buildTimeIndependentOceanWaveModalSpectrum(std::span<const OceanWaveSpectralModeGeometry> activeModes,
                                                       std::span<const OceanWaveComplexSample> gaussianDraws,
                                                       double inverseRootPeakWavenumber, double windCosine,
                                                       double windSine,
                                                       std::vector<OceanWaveActiveModalEntry>& modalEntriesOut,
                                                       float& normalizationScaleOut, bool& populatedOut) {
    modalEntriesOut.clear();
    modalEntriesOut.reserve(activeModes.size() / 2U + 16U);
    double totalModalSquaredMagnitude = 0.0;
    for (std::size_t modeIndex = 0U; modeIndex < activeModes.size(); ++modeIndex) {
        const OceanWaveSpectralModeGeometry& mode = activeModes[modeIndex];
        const double cosineDeltaAngle = static_cast<double>(mode.unitDirectionHorizontal) * windCosine +
                                        static_cast<double>(mode.unitDirectionVertical) * windSine;
        if (!(cosineDeltaAngle > 0.0)) {
            continue;
        }
        const double forwardHemisphereWindow = math::evaluateSmoothStep(0.0, 0.15, cosineDeltaAngle);
        const double frequencyRatio = static_cast<double>(mode.rootWavenumber) * inverseRootPeakWavenumber;
        const double jonswapShape = evaluateJonswapSpectralShape(frequencyRatio, 1.0, jonswapPeakEnhancementGamma);
        if (!(jonswapShape > 1.0e-18)) {
            continue;
        }
        const double spreadingExponent = computeHasselmannDirectionalSpreadingExponent(frequencyRatio);
        const double spreadingNormalization = computeCosineSpreadingNormalization(spreadingExponent);
        const double halfCosineSquared = std::clamp(0.5 * (1.0 + cosineDeltaAngle), 0.0, 1.0);
        const double directionalDensity =
            spreadingNormalization * std::pow(halfCosineSquared, spreadingExponent) * forwardHemisphereWindow;
        const double spectralEnergy =
            static_cast<double>(mode.spectralJacobianWeight) * jonswapShape * directionalDensity;
        if (!(spectralEnergy > 1.0e-22)) {
            continue;
        }

        const double amplitudeScale = std::sqrt(spectralEnergy);
        const OceanWaveComplexSample& draw = gaussianDraws[modeIndex];
        const double baseReal = amplitudeScale * static_cast<double>(draw.realPart);
        const double baseImaginary = amplitudeScale * static_cast<double>(draw.imaginaryPart);
        totalModalSquaredMagnitude += baseReal * baseReal + baseImaginary * baseImaginary;
        modalEntriesOut.push_back(OceanWaveActiveModalEntry{
            .gridFlatIndex = mode.gridFlatIndex,
            .rootWavenumber = mode.rootWavenumber,
            .baseReal = baseReal,
            .baseImaginary = baseImaginary,
        });
    }

    if (!(totalModalSquaredMagnitude > 1.0e-24)) {
        modalEntriesOut.clear();
        normalizationScaleOut = 0.0f;
        populatedOut = false;
        return;
    }
    // Parseval identity for one-sided analytic signal: Var(Re) == Var(Im) == 0.5 * sum |Z(k)|^2 -> scale by sqrt(2 /
    // sum).
    normalizationScaleOut = static_cast<float>(std::sqrt(2.0 / totalModalSquaredMagnitude));
    populatedOut = true;
}

// Evolves precomputed forward-hemisphere modal amplitudes to scaledElapsedTimeRootMeters and runs the 64x64 2D IFFT.
// Restricting nonzero Fourier modes strictly to the forward wind hemisphere k . w > 0 ensures Z(k) * Z(-k) == 0
// identically, yielding exact zero spatial mean for both eta and Stokes 2nd-order (eta^2 - hilbert^2).
inline void synthesizeOceanWaveScaleGridFromModalSpectrum(std::span<const OceanWaveActiveModalEntry> modalEntries,
                                                          float normalizationScale, bool spectrumPopulated,
                                                          double scaledElapsedTimeRootMeters,
                                                          OceanWaveComplexGrid& gridOut, bool& populatedOut) noexcept {
    gridOut.fill(OceanWaveComplexSample{});
    if (!spectrumPopulated || modalEntries.empty()) {
        populatedOut = false;
        return;
    }
    for (const OceanWaveActiveModalEntry& entry : modalEntries) {
        // Modular double-precision phase reduction prevents precision loss at large elapsed simulation times.
        const double phaseRadians =
            reduceWavePhaseRadians(-static_cast<double>(entry.rootWavenumber) * scaledElapsedTimeRootMeters);
        const double phaseCosine = std::cos(phaseRadians);
        const double phaseSine = std::sin(phaseRadians);
        gridOut[entry.gridFlatIndex] = OceanWaveComplexSample{
            static_cast<float>(entry.baseReal * phaseCosine - entry.baseImaginary * phaseSine) * normalizationScale,
            static_cast<float>(entry.baseReal * phaseSine + entry.baseImaginary * phaseCosine) * normalizationScale,
        };
    }
    computeInverseFastFourierTransformTwoDimensional64(gridOut);
    populatedOut = true;
}

// Computes the exact energy-weighted root-mean-square stereographic wavenumber [rad/m] of one synthesized 64x64 JONSWAP
// scale tile so spatial gradients of the cached analytic Hilbert conjugate (grad H = sum k_vec * eta_k) normalize
// cleanly into the 2D multi-directional wave propagation flux vector sum (k_hat * eta_k) with zero extra IFFTs.
[[nodiscard]] inline double computeOceanWaveScaleRootMeanSquareWavenumber(
    std::size_t scaleIndex, double peakWavenumberRadiansPerMeter) noexcept {
    if (scaleIndex >= oceanWaveScaleCount || !std::isfinite(peakWavenumberRadiansPerMeter) ||
        !(peakWavenumberRadiansPerMeter > 0.0)) {
        return 0.0;
    }

    struct CachedScaleWavenumber {
        bool valid = false;
        double peakWavenumber = 0.0;
        double rootMeanSquareWavenumber = 0.0;
    };

    thread_local std::array<CachedScaleWavenumber, oceanWaveScaleCount> scaleCache{};
    CachedScaleWavenumber& entry = scaleCache[scaleIndex];
    if (entry.valid && entry.peakWavenumber == peakWavenumberRadiansPerMeter) {
        return entry.rootMeanSquareWavenumber;
    }

    const OceanWaveScaleGeometryTables& geometry = getOceanWaveScaleGeometryTables();
    const auto& modes = geometry.activeModes[scaleIndex];
    const std::size_t modeCount = geometry.activeModeCounts[scaleIndex];
    const double inverseRootPeakWavenumber = 1.0 / std::sqrt(peakWavenumberRadiansPerMeter);
    double totalWeight = 0.0;
    double wavenumberSquaredWeight = 0.0;
    for (std::size_t modeIndex = 0U; modeIndex < modeCount; ++modeIndex) {
        const OceanWaveSpectralModeGeometry& mode = modes[modeIndex];
        const double rootWavenumber = static_cast<double>(mode.rootWavenumber);
        const double frequencyRatio = rootWavenumber * inverseRootPeakWavenumber;
        const double jonswapShape = evaluateJonswapSpectralShape(frequencyRatio, 1.0, jonswapPeakEnhancementGamma);
        if (!(jonswapShape > 1.0e-18)) {
            continue;
        }
        const double modeWeight = static_cast<double>(mode.spectralJacobianWeight) * jonswapShape;
        const double wavenumber = rootWavenumber * rootWavenumber;
        totalWeight += modeWeight;
        wavenumberSquaredWeight += modeWeight * wavenumber * wavenumber;
    }
    const double rootMeanSquareWavenumber = (totalWeight > 1.0e-24 && wavenumberSquaredWeight > 0.0)
                                                ? std::sqrt(wavenumberSquaredWeight / totalWeight)
                                                : 0.0;
    entry = {true, peakWavenumberRadiansPerMeter, rootMeanSquareWavenumber};
    return rootMeanSquareWavenumber;
}

} // namespace derivean::simulation::columnHydrosphere::detail
