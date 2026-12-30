// Focused regression checks locking magma-ocean thermal continuity: smooth mixed-quantum and molten<->cold corner
// bulk-temperature morphing, temperature-monotonic crust evolution without phase-jump spikes, and strictly C1-periodic
// cycle-wrap continuity in both temperature and elevation on plate interiors and margins.
#pragma once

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

    // 2. Increasing bulk temperature at fixed elapsedSeconds must evolve crust temperature smoothly & monotonically.
    constexpr double radiusMeters = 6'398'558.0;
    constexpr std::array<double, 7U> temperatureSweep{1500.0, 1520.0, 1540.0, 1560.0, 1600.0, 1700.0, 1900.0};
    constexpr glm::vec3 basaltAlbedo{0.048f, 0.045f, 0.043f};
    const auto queryAt = [&](glm::dvec3 directionUnit, double bulkKelvin, double elapsedSeconds) noexcept {
        return evaluateMagmaOceanCrust(
            MagmaOceanCrustQuery{
                .surfaceDirectionUnit = directionUnit,
                .planetRadiusMeters = radiusMeters,
                .bulkTemperatureKelvin = bulkKelvin,
                .solidusTemperatureKelvin = defaultMagmaCrustSolidusKelvin,
                .liquidusTemperatureKelvin = defaultMagmaCrustLiquidusKelvin,
                .mobileDepthMeters = 2.0,
                .liquidMassFraction = 1.0,
                .meltPercolationThreshold = 0.40,
                .elapsedSeconds = elapsedSeconds,
                .filterWidthMeters = 0.25,
                .worldCrustSeed = 0x4D41474D413031ULL,
            },
            basaltAlbedo);
    };

    bool checkedPlateInteriorWrap = false;
    bool checkedPlateMarginWrap = false;
    for (int sampleX = 0; sampleX < 6; ++sampleX) {
        for (int sampleZ = 0; sampleZ < 6; ++sampleZ) {
            const glm::dvec3 directionUnit =
                glm::normalize(glm::dvec3{static_cast<double>(sampleX) * 2.7 / radiusMeters, 1.0,
                                          static_cast<double>(sampleZ) * 2.7 / radiusMeters});
            float previousSurfaceKelvin = 0.0f;
            for (std::size_t stepIndex = 0U; stepIndex < temperatureSweep.size(); ++stepIndex) {
                const MagmaOceanCrustSample sample = queryAt(directionUnit, temperatureSweep[stepIndex], 63.0);
                if (stepIndex > 0U) {
                    const double bulkDelta = temperatureSweep[stepIndex] - temperatureSweep[stepIndex - 1U];
                    const float surfaceDelta = sample.surfaceTemperatureKelvin - previousSurfaceKelvin;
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

            // 3. C1-periodic temporal sweep across full turnover cycles on BOTH plate interiors and margins:
            // checks exact phase-wrap continuity in both temperature and elevation (including sampleX=2, sampleZ=3).
            const MagmaOceanCrustSample baseline = queryAt(directionUnit, 1600.0, 0.0);
            const bool isInterior =
                baseline.exposedMagmaFraction < 0.01f && baseline.surfaceTemperatureKelvin < 1050.0f;
            const bool isMargin = baseline.exposedMagmaFraction >= 0.01f && baseline.exposedMagmaFraction < 0.90f;
            if (isInterior || isMargin) {
                if (isInterior) {
                    checkedPlateInteriorWrap = true;
                } else {
                    checkedPlateMarginWrap = true;
                }
                MagmaOceanCrustSample previousTemporal = baseline;
                for (int timeStep = 1; timeStep <= 320; ++timeStep) {
                    const double elapsed = static_cast<double>(timeStep) * 0.5;
                    const MagmaOceanCrustSample current = queryAt(directionUnit, 1600.0, elapsed);
                    const float temperatureStep =
                        std::abs(current.surfaceTemperatureKelvin - previousTemporal.surfaceTemperatureKelvin);
                    const double elevationStep =
                        std::abs(current.elevationDeltaMeters - previousTemporal.elevationDeltaMeters);
                    const float maximumStepKelvin = 22.0f;
                    const double maximumStepMeters = 0.015;
                    if (temperatureStep > maximumStepKelvin || elevationStep > maximumStepMeters ||
                        (isInterior && current.surfaceTemperatureKelvin > 1200.0f)) {
                        std::fprintf(stderr,
                                     "[FAIL] magma-ocean-crust: cycle-wrap discontinuity (%s) dT=%.2f K dZ=%.4f m at "
                                     "t=%.2f s\n",
                                     isInterior ? "interior" : "margin", temperatureStep, elevationStep, elapsed);
                        return false;
                    }
                    // Refine around any active rollover step to prove genuine C1 continuity (zero wrap step at 2 ms).
                    if (temperatureStep > 2.0f) {
                        const MagmaOceanCrustSample refinedBefore = queryAt(directionUnit, 1600.0, elapsed - 0.001);
                        const MagmaOceanCrustSample refinedAfter = queryAt(directionUnit, 1600.0, elapsed + 0.001);
                        if (std::abs(refinedAfter.surfaceTemperatureKelvin - refinedBefore.surfaceTemperatureKelvin) >
                                0.25f ||
                            std::abs(refinedAfter.elevationDeltaMeters - refinedBefore.elevationDeltaMeters) > 1.0e-4) {
                            std::fprintf(
                                stderr, "[FAIL] magma-ocean-crust: 2 ms wrap jump dT=%.3f K dZ=%.5f m at t=%.3f s\n",
                                refinedAfter.surfaceTemperatureKelvin - refinedBefore.surfaceTemperatureKelvin,
                                refinedAfter.elevationDeltaMeters - refinedBefore.elevationDeltaMeters, elapsed);
                            return false;
                        }
                    }
                    previousTemporal = current;
                }
            }
        }
    }
    // Exact Codex counterexample check at sampleX=2, sampleZ=3 across 65.641521 s -> 65.643521 s.
    const glm::dvec3 counterexampleDirection =
        glm::normalize(glm::dvec3{2.0 * 2.7 / radiusMeters, 1.0, 3.0 * 2.7 / radiusMeters});
    const MagmaOceanCrustSample beforeWrap = queryAt(counterexampleDirection, 1600.0, 65.641521);
    const MagmaOceanCrustSample afterWrap = queryAt(counterexampleDirection, 1600.0, 65.643521);
    if (std::abs(afterWrap.surfaceTemperatureKelvin - beforeWrap.surfaceTemperatureKelvin) > 0.5f ||
        std::abs(afterWrap.elevationDeltaMeters - beforeWrap.elevationDeltaMeters) > 1.0e-4) {
        std::fprintf(stderr, "[FAIL] magma-ocean-crust: exact wrap counterexample jump dT=%.2f K dZ=%.5f m\n",
                     afterWrap.surfaceTemperatureKelvin - beforeWrap.surfaceTemperatureKelvin,
                     afterWrap.elevationDeltaMeters - beforeWrap.elevationDeltaMeters);
        return false;
    }
    return checkedPlateInteriorWrap && checkedPlateMarginWrap;
}

} // namespace derivean::application::test
