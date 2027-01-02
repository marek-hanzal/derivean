#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalOrogenicPlanetaryBasis.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace derivean::engine::terrainArchetypes::detail {

struct StratifiedIncisionWallSculptSample {
    double wallCoordinateDelta = 0.0;
    double talusFanDepositMeters = 0.0;
    double talusFanWeight = 0.0;
    double verticalFluteMask = 0.0;
    double alcoveReEntrantMask = 0.0;
};

// Vertical tectonic jointing flutes (20-90 m), scalloped headward rim alcoves, and coalescing conical cliff-base
// talus/debris fans radiating from cliff re-entrants onto inner shale benches (Howard & Selby 1994; Howard 1995;
// Musgrave et al. 1989; docs/credits.md).
[[nodiscard]] inline StratifiedIncisionWallSculptSample evaluateStratifiedIncisionWallSculpting(
    const core::Vector3Double& sphereSurfaceMeters, double combinedWallCoordinate, double vigor,
    double horizontalFilterWidthMeters, const std::array<OrogenicPlanetaryAxisFrame, 6U>& frames,
    std::uint64_t seed) noexcept {
    StratifiedIncisionWallSculptSample output{};
    const double wallPerturbationMask = evaluateHermiteSmoothStep(0.040, 0.11, combinedWallCoordinate) *
                                        (1.0 - evaluateHermiteSmoothStep(0.88, 0.96, combinedWallCoordinate));
    if (!(wallPerturbationMask > 1.0e-4)) {
        return output;
    }

    const double nyquistButtressCoarse = evaluateWavelengthNyquistWeight(460.0, horizontalFilterWidthMeters);
    const double nyquistButtressMedium = evaluateWavelengthNyquistWeight(185.0, horizontalFilterWidthMeters);
    const double nyquistAlcove = evaluateWavelengthNyquistWeight(86.0, horizontalFilterWidthMeters);

    // 1. Macro amphitheater rock-buttress spurs & indented chimneys (460 m / 185 m / 86 m alcoves). Sub-50 m
    //    flutes (46 m / 22 m) are synthesized by world-locked 5.88 m Live Meso so canyon walls never grow flutes
    //    across near clipmap rings during flight.
    double wallDelta = 0.0;
    double reEntrantDriver = 0.0;
    if (nyquistButtressCoarse > 1.0e-4) {
        const double ridgeCoarse =
            evaluateSharpRidgedOctave(sphereSurfaceMeters, frames[0U], 460.0, 1.55, seed ^ 0x42555431ULL);
        wallDelta += 0.118 * nyquistButtressCoarse * (ridgeCoarse - 0.45);
        reEntrantDriver += 0.42 * (1.0 - ridgeCoarse);
    }
    if (nyquistButtressMedium > 1.0e-4) {
        const double ridgeMedium =
            evaluateSharpRidgedOctave(sphereSurfaceMeters, frames[2U], 185.0, 1.70, seed ^ 0x42555432ULL);
        wallDelta += 0.068 * nyquistButtressMedium * (ridgeMedium - 0.45);
        reEntrantDriver += 0.36 * (1.0 - ridgeMedium);
    }
    if (nyquistAlcove > 1.0e-4) {
        const double alcoveRidge =
            evaluateSharpRidgedOctave(sphereSurfaceMeters, frames[4U], 86.0, 1.85, seed ^ 0x414C435631ULL);
        const double alcoveComplement = 1.0 - alcoveRidge;
        const double scallopShape = (alcoveRidge - 0.45) - 0.32 * (alcoveComplement * alcoveComplement - 0.31);
        wallDelta += 0.036 * nyquistAlcove * scallopShape;
        reEntrantDriver += 0.32 * alcoveComplement * nyquistAlcove;
    }

    const double flutedWall = std::clamp(combinedWallCoordinate + wallDelta * wallPerturbationMask, 0.0, 1.5);
    const double alcoveReEntrantMask = std::clamp(evaluateHermiteSmoothStep(0.28, 0.86, reEntrantDriver), 0.0, 1.0);

    // 2. Coalescing conical talus/debris fans spilling out of cliff re-entrants onto the broad Bright Angel shale
    //    bench (u: 0.18..0.39) and middle Supai terrace shelves (u: 0.45..0.55). Preserves the analytic macro apron
    //    mean across coarse filter widths while Nyquist-gating only the zero-mean 140 m fan-lobe modulation.
    const double nyquistTalusCoarse = evaluateWavelengthNyquistWeight(140.0, horizontalFilterWidthMeters);
    double talusDepositMeters = 0.0;
    double talusFanWeight = 0.0;
    if (flutedWall > 0.175 && flutedWall < 0.76) {
        constexpr double analyticMeanFanShape = 0.36;
        double resolvedFanShape = analyticMeanFanShape;
        double fanCoalescence = 0.50;
        if (nyquistTalusCoarse > 1.0e-4) {
            const double fanLobeCoarse =
                0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 140.0, seed ^ 0x54414C4631ULL);
            fanCoalescence = std::clamp(0.45 * alcoveReEntrantMask + 0.55 * fanLobeCoarse, 0.0, 1.0);
            const double rawFanShape = fanCoalescence * (0.45 + 0.55 * fanCoalescence);
            resolvedFanShape = analyticMeanFanShape + nyquistTalusCoarse * (rawFanShape - analyticMeanFanShape);
        }

        // Redwall cliff-foot apron: thickest at the precipice base (u ~ 0.355), tapering smoothly down to u ~ 0.185.
        const double redwallApronRunout = evaluateHermiteSmoothStep(0.185, 0.355, flutedWall) *
                                          (1.0 - evaluateHermiteSmoothStep(0.362, 0.408, flutedWall));
        // Upper Supai ledge-base talus cones banking below the first and second redbed cliff risers.
        const double supaiApronOne = evaluateHermiteSmoothStep(0.452, 0.525, flutedWall) *
                                     (1.0 - evaluateHermiteSmoothStep(0.530, 0.558, flutedWall));
        const double supaiApronTwo = evaluateHermiteSmoothStep(0.562, 0.630, flutedWall) *
                                     (1.0 - evaluateHermiteSmoothStep(0.635, 0.662, flutedWall));
        const double supaiApronRunout = std::max(supaiApronOne, supaiApronTwo);

        talusDepositMeters = vigor * (38.0 * redwallApronRunout + 13.5 * supaiApronRunout) * resolvedFanShape;
        talusFanWeight = std::clamp(nyquistTalusCoarse * std::max(redwallApronRunout, 0.72 * supaiApronRunout) *
                                        evaluateHermiteSmoothStep(0.22, 0.78, fanCoalescence),
                                    0.0, 1.0);
    }

    output.wallCoordinateDelta = wallDelta * wallPerturbationMask;
    output.talusFanDepositMeters = talusDepositMeters;
    output.talusFanWeight = talusFanWeight;
    output.verticalFluteMask = 0.0;
    output.alcoveReEntrantMask = alcoveReEntrantMask;
    return output;
}

} // namespace derivean::engine::terrainArchetypes::detail
