// Focused regression checks locking magma-ocean thermal continuity: smooth corner bulk-temperature blending across
// temporal chunk morphs, temperature-monotonic crust evolution without convective phase-jump spikes, and
// margin-confined rollover without whole-plate interior flashing.
#pragma once

#include "regional-surface-geometry/fn/PackSurfaceChunkMagmaCrust.hpp"
#include "surface-relief/constant/MagmaOceanCrustConstants.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::application::test {

[[nodiscard]] inline bool verifyMagmaOceanThermalContinuity() noexcept {
    using namespace engine::surfaceExplorer;
    using namespace render::world;

    // 1. Temporal chunk morph header blending must interpolate all 4 corner bulk temperatures smoothly (no 0.5 snap).
    constexpr int last = static_cast<int>(heightfieldVerticesPerSide - 1U);
    SurfaceChunkMagmaCrustAccumulator coolChunk{};
    SurfaceChunkMagmaCrustAccumulator hotChunk{};
    constexpr std::array<float, 4U> coolCorners{1520.0f, 1524.0f, 1522.0f, 1526.0f};
    constexpr std::array<float, 4U> hotCorners{1820.0f, 1824.0f, 1822.0f, 1826.0f};
    constexpr std::array<std::array<int, 2U>, 4U> coordinates{{{0, 0}, {0, last}, {last, 0}, {last, last}}};
    for (std::size_t corner = 0U; corner < 4U; ++corner) {
        accumulateSurfaceChunkMagmaCrustVertex(coolChunk, coordinates[corner][0U], coordinates[corner][1U],
                                               {1.0f, coolCorners[corner], false});
        accumulateSurfaceChunkMagmaCrustVertex(hotChunk, coordinates[corner][0U], coordinates[corner][1U],
                                               {1.0f, hotCorners[corner], false});
    }
    const float sourceWord = packSurfaceChunkMagmaCrustHeaderWord(coolChunk);
    const float targetWord = packSurfaceChunkMagmaCrustHeaderWord(hotChunk);
    constexpr std::array<float, 5U> weights{0.0f, 0.25f, 0.5f, 0.75f, 1.0f};
    std::array<float, 4U> previousCorners{};
    for (std::size_t stepIndex = 0U; stepIndex < weights.size(); ++stepIndex) {
        const float weight = weights[stepIndex];
        const auto unpacked = unpackSurfaceChunkMagmaCrustHeaderWord(
            blendPackedSurfaceChunkMagmaCrustHeaderWord(sourceWord, targetWord, weight));
        if (!unpacked.valid) {
            std::fprintf(stderr, "[FAIL] magma-ocean-crust: blended magma header invalid at weight=%.2f\n", weight);
            return false;
        }
        for (std::size_t corner = 0U; corner < 4U; ++corner) {
            const float expected = coolCorners[corner] + weight * (hotCorners[corner] - coolCorners[corner]);
            const float actual = unpacked.cornerBulkTemperaturesKelvin[corner];
            if (std::abs(actual - expected) > 2.0f || (stepIndex > 0U && actual < previousCorners[corner])) {
                std::fprintf(stderr, "[FAIL] magma-ocean-crust: morph blend discontinuity actual=%.1f expected=%.1f\n",
                             actual, expected);
                return false;
            }
            previousCorners[corner] = actual;
        }
    }

    // 2. Increasing bulk temperature at fixed elapsedSeconds must evolve crust temperature smoothly & monotonically
    // without phase-jump re-glowing spikes across any sampled basalt plate.
    constexpr double radiusMeters = 6'398'558.0;
    constexpr std::array<double, 7U> temperatureSweep{1500.0, 1520.0, 1540.0, 1560.0, 1600.0, 1700.0, 1900.0};
    constexpr glm::vec3 basaltAlbedo{0.048f, 0.045f, 0.043f};
    bool checkedPlateInteriorStillness = false;
    for (int sampleX = 0; sampleX < 6; ++sampleX) {
        for (int sampleZ = 0; sampleZ < 6; ++sampleZ) {
            const glm::dvec3 directionUnit =
                glm::normalize(glm::dvec3{static_cast<double>(sampleX) * 2.7 / radiusMeters, 1.0,
                                          static_cast<double>(sampleZ) * 2.7 / radiusMeters});
            float previousSurfaceKelvin = 0.0f;
            for (std::size_t stepIndex = 0U; stepIndex < temperatureSweep.size(); ++stepIndex) {
                const MagmaOceanCrustSample sample = evaluateMagmaOceanCrust(
                    MagmaOceanCrustQuery{
                        .surfaceDirectionUnit = directionUnit,
                        .planetRadiusMeters = radiusMeters,
                        .bulkTemperatureKelvin = temperatureSweep[stepIndex],
                        .solidusTemperatureKelvin = defaultMagmaCrustSolidusKelvin,
                        .liquidusTemperatureKelvin = defaultMagmaCrustLiquidusKelvin,
                        .mobileDepthMeters = 2.0,
                        .liquidMassFraction = 1.0,
                        .meltPercolationThreshold = 0.40,
                        .elapsedSeconds = 63.0,
                        .filterWidthMeters = 0.25,
                        .worldCrustSeed = 0x4D41474D413031ULL,
                    },
                    basaltAlbedo);
                if (stepIndex > 0U) {
                    const double bulkDelta = temperatureSweep[stepIndex] - temperatureSweep[stepIndex - 1U];
                    const float surfaceDelta = sample.surfaceTemperatureKelvin - previousSurfaceKelvin;
                    // On plate interiors temperature tracks bulk heating smoothly; on a steep rift wall (~5,000 K/m)
                    // physical fissure widening with superheat smoothly warms the margin without negative dips or
                    // spikes.
                    const bool isRiftEdge = sample.exposedMagmaFraction > 0.02f && sample.exposedMagmaFraction < 0.98f;
                    const float maximumAllowedJumpKelvin =
                        static_cast<float>(bulkDelta * 1.5 + (isRiftEdge ? 180.0 : 35.0));
                    if (surfaceDelta < -1.0f || surfaceDelta > maximumAllowedJumpKelvin) {
                        std::fprintf(
                            stderr, "[FAIL] magma-ocean-crust: non-monotonic thermal jump dT=%.1f K for dBulk=%.1f K\n",
                            surfaceDelta, bulkDelta);
                        return false;
                    }
                }
                previousSurfaceKelvin = sample.surfaceTemperatureKelvin;
            }

            // 3. Plate interiors far from rifts must never flash like a whole-plate LED across a full turnover cycle.
            const MagmaOceanCrustSample baseline = evaluateMagmaOceanCrust(
                MagmaOceanCrustQuery{
                    .surfaceDirectionUnit = directionUnit,
                    .planetRadiusMeters = radiusMeters,
                    .bulkTemperatureKelvin = 1600.0,
                    .solidusTemperatureKelvin = defaultMagmaCrustSolidusKelvin,
                    .liquidusTemperatureKelvin = defaultMagmaCrustLiquidusKelvin,
                    .mobileDepthMeters = 2.0,
                    .liquidMassFraction = 1.0,
                    .meltPercolationThreshold = 0.40,
                    .elapsedSeconds = 0.0,
                    .filterWidthMeters = 0.25,
                    .worldCrustSeed = 0x4D41474D413031ULL,
                },
                basaltAlbedo);
            if (baseline.exposedMagmaFraction < 0.01f && baseline.surfaceTemperatureKelvin < 1050.0f) {
                checkedPlateInteriorStillness = true;
                for (int timeStep = 0; timeStep <= 60; ++timeStep) {
                    const MagmaOceanCrustSample temporal = evaluateMagmaOceanCrust(
                        MagmaOceanCrustQuery{
                            .surfaceDirectionUnit = directionUnit,
                            .planetRadiusMeters = radiusMeters,
                            .bulkTemperatureKelvin = 1600.0,
                            .solidusTemperatureKelvin = defaultMagmaCrustSolidusKelvin,
                            .liquidusTemperatureKelvin = defaultMagmaCrustLiquidusKelvin,
                            .mobileDepthMeters = 2.0,
                            .liquidMassFraction = 1.0,
                            .meltPercolationThreshold = 0.40,
                            .elapsedSeconds = static_cast<double>(timeStep) * 2.0,
                            .filterWidthMeters = 0.25,
                            .worldCrustSeed = 0x4D41474D413031ULL,
                        },
                        basaltAlbedo);
                    if (temporal.surfaceTemperatureKelvin > 1200.0f) {
                        std::fprintf(stderr, "[FAIL] magma-ocean-crust: plate interior flashed to %.1f K at t=%.1f s\n",
                                     temporal.surfaceTemperatureKelvin, static_cast<double>(timeStep) * 2.0);
                        return false;
                    }
                }
            }
        }
    }
    if (!checkedPlateInteriorStillness) {
        std::fprintf(stderr, "[FAIL] magma-ocean-crust: failed to locate dark basalt plate interior sample\n");
        return false;
    }
    return true;
}

} // namespace derivean::application::test
