#pragma once

#include "column-hydrosphere/fn/OceanWaveFourierTransform.hpp"
#include "column-hydrosphere/fn/OceanWaveSpectralSynthesis.hpp"
#include "column-hydrosphere/fn/OceanWaveStereographicCharts.hpp"
#include "math/fn/Smoothstep.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <span>

namespace derivean::simulation::columnHydrosphere::detail {

struct OceanWaveSpectralModeGeometry {
    std::uint16_t gridFlatIndex = 0U;
    float rootWavenumber = 0.0f;
    float unitDirectionHorizontal = 0.0f;
    float unitDirectionVertical = 0.0f;
    float spectralJacobianWeight = 0.0f;
};

struct OceanWaveScaleGeometryTables {
    std::array<std::array<OceanWaveSpectralModeGeometry, oceanWaveGridCellCount>, oceanWaveScaleCount> activeModes{};
    std::array<std::size_t, oceanWaveScaleCount> activeModeCounts{};
};

[[nodiscard]] inline std::uint64_t advanceOceanWaveSplitMix64(std::uint64_t& state) noexcept {
    state += 0x9e3779b97f4a7c15ULL;
    std::uint64_t mixed = state;
    mixed = (mixed ^ (mixed >> 30U)) * 0xbf58476d1ce4e5b9ULL;
    mixed = (mixed ^ (mixed >> 27U)) * 0x94d049bb133111ebULL;
    return mixed ^ (mixed >> 31U);
}

[[nodiscard]] inline double reduceWavePhaseRadians(double phaseRadians) noexcept {
    constexpr double twoPi = 2.0 * std::numbers::pi;
    constexpr double inverseTwoPi = 1.0 / twoPi;
    return phaseRadians - twoPi * std::rint(phaseRadians * inverseTwoPi);
}

[[nodiscard]] inline OceanWaveComplexSample generateDeterministicComplexGaussianDraw(
    std::uint64_t planetSeed, std::size_t faceIndex, std::size_t scaleIndex, std::uint16_t gridFlatIndex) noexcept {
    std::uint64_t state = planetSeed ^ (static_cast<std::uint64_t>(faceIndex + 1U) * 0x9e3779b97f4a7c15ULL) ^
                          (static_cast<std::uint64_t>(scaleIndex + 1U) * 0xbf58476d1ce4e5b9ULL) ^
                          (static_cast<std::uint64_t>(gridFlatIndex + 1U) * 0x94d049bb133111ebULL);
    constexpr double inverseFiftyThreeBits = 1.0 / 9007199254740992.0;
    const double uniformRadius =
        (static_cast<double>(advanceOceanWaveSplitMix64(state) >> 11U) + 0.5) * inverseFiftyThreeBits;
    const double uniformAngle = static_cast<double>(advanceOceanWaveSplitMix64(state) >> 11U) * inverseFiftyThreeBits;
    // Cap rare >3.2-sigma Rayleigh outliers so no single discrete mode monopolizes a finite tile realization.
    const double gaussianRadius = std::min(std::sqrt(-2.0 * std::log(uniformRadius)), 3.2);
    const double normalizedAmplitude = 0.7071067811865475 * gaussianRadius;
    const double phaseRadians = (2.0 * std::numbers::pi) * uniformAngle;
    return OceanWaveComplexSample{
        static_cast<float>(normalizedAmplitude * std::cos(phaseRadians)),
        static_cast<float>(normalizedAmplitude * std::sin(phaseRadians)),
    };
}

// Precomputed immutable geometry for non-DC, non-Nyquist active wavevectors of both incommensurate scales.
[[nodiscard]] inline const OceanWaveScaleGeometryTables& getOceanWaveScaleGeometryTables() noexcept {
    static const OceanWaveScaleGeometryTables tables = []() {
        OceanWaveScaleGeometryTables built{};
        constexpr std::size_t nyquistIndex = oceanWaveGridResolution / 2U;
        constexpr double inverseNyquist = 1.0 / static_cast<double>(nyquistIndex);
        for (std::size_t scaleIndex = 0U; scaleIndex < oceanWaveScaleCount; ++scaleIndex) {
            const double fundamentalWavenumber = (2.0 * std::numbers::pi) / oceanWavePatchLengthsMeters[scaleIndex];
            const double wavenumberCellArea = fundamentalWavenumber * fundamentalWavenumber;
            auto& modeList = built.activeModes[scaleIndex];
            std::size_t modeCount = 0U;
            for (std::size_t modeHorizontal = 0U; modeHorizontal < oceanWaveGridResolution; ++modeHorizontal) {
                if (modeHorizontal == nyquistIndex) {
                    continue;
                }
                const int signedHorizontal =
                    modeHorizontal < nyquistIndex
                        ? static_cast<int>(modeHorizontal)
                        : static_cast<int>(modeHorizontal) - static_cast<int>(oceanWaveGridResolution);
                for (std::size_t modeVertical = 0U; modeVertical < oceanWaveGridResolution; ++modeVertical) {
                    if (modeVertical == nyquistIndex || (modeHorizontal == 0U && modeVertical == 0U)) {
                        continue;
                    }
                    const int signedVertical =
                        modeVertical < nyquistIndex
                            ? static_cast<int>(modeVertical)
                            : static_cast<int>(modeVertical) - static_cast<int>(oceanWaveGridResolution);
                    const double horizontalDouble = static_cast<double>(signedHorizontal);
                    const double verticalDouble = static_cast<double>(signedVertical);
                    const double gridRadius =
                        std::sqrt(horizontalDouble * horizontalDouble + verticalDouble * verticalDouble);
                    const double normalizedRadius = gridRadius * inverseNyquist;
                    const double isotropicCutoff = 1.0 - math::evaluateSmoothStep(0.75, 0.95, normalizedRadius);
                    if (!(isotropicCutoff > 1.0e-9)) {
                        continue;
                    }
                    const double wavenumber = fundamentalWavenumber * gridRadius;
                    const double partitionWeight = evaluateOceanWaveScalePartitionWeight(scaleIndex, wavenumber);
                    if (!(partitionWeight > 1.0e-9)) {
                        continue;
                    }
                    const double rootWavenumber = std::sqrt(wavenumber);
                    const double jacobianWeight =
                        partitionWeight * isotropicCutoff * (0.5 / (wavenumber * rootWavenumber)) * wavenumberCellArea;
                    const double inverseGridRadius = 1.0 / gridRadius;
                    modeList[modeCount++] = OceanWaveSpectralModeGeometry{
                        .gridFlatIndex =
                            static_cast<std::uint16_t>(modeHorizontal * oceanWaveGridResolution + modeVertical),
                        .rootWavenumber = static_cast<float>(rootWavenumber),
                        .unitDirectionHorizontal = static_cast<float>(horizontalDouble * inverseGridRadius),
                        .unitDirectionVertical = static_cast<float>(verticalDouble * inverseGridRadius),
                        .spectralJacobianWeight = static_cast<float>(jacobianWeight),
                    };
                }
            }
            built.activeModeCounts[scaleIndex] = modeCount;
        }
        return built;
    }();
    return tables;
}

struct PreparedOceanWaveSeedBasis {
    bool initialized = false;
    std::uint64_t planetSeed = 0U;
    std::array<std::array<std::array<OceanWaveComplexSample, oceanWaveGridCellCount>, oceanWaveScaleCount>,
               oceanWaveCubeFaceCount>
        complexGaussianDraws{};
};

inline void ensurePreparedOceanWaveSeedBasis(PreparedOceanWaveSeedBasis& basis, std::uint64_t planetSeed) noexcept {
    if (basis.initialized && basis.planetSeed == planetSeed) {
        return;
    }
    const OceanWaveScaleGeometryTables& geometry = getOceanWaveScaleGeometryTables();
    for (std::size_t faceIndex = 0U; faceIndex < oceanWaveCubeFaceCount; ++faceIndex) {
        for (std::size_t scaleIndex = 0U; scaleIndex < oceanWaveScaleCount; ++scaleIndex) {
            const auto& activeModes = geometry.activeModes[scaleIndex];
            const std::size_t modeCount = geometry.activeModeCounts[scaleIndex];
            auto& draws = basis.complexGaussianDraws[faceIndex][scaleIndex];
            for (std::size_t modeIndex = 0U; modeIndex < modeCount; ++modeIndex) {
                draws[modeIndex] = generateDeterministicComplexGaussianDraw(planetSeed, faceIndex, scaleIndex,
                                                                            activeModes[modeIndex].gridFlatIndex);
            }
        }
    }
    basis.planetSeed = planetSeed;
    basis.initialized = true;
}

} // namespace derivean::simulation::columnHydrosphere::detail
