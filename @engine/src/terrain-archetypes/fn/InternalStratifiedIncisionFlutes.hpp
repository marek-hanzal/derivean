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
    const double nyquistFluteMedium = evaluateWavelengthNyquistWeight(46.0, horizontalFilterWidthMeters);
    const double nyquistFluteFine = evaluateWavelengthNyquistWeight(22.0, horizontalFilterWidthMeters);

    // 1. Macro amphitheater rock-buttress spurs & indented chimneys (460 m / 185 m).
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

    // 2. Scalloped headward rim alcoves (86 m) and conjugate vertical jointing flutes (46 m / 22 m) focused strictly
    //    on resistant cliff risers (caprock rim, Supai redbed cliffs, Redwall precipice, and basal brink) so flat
    //    intervening benches stay smooth terraced sandstone shelves with zero circular dimples.
    const double caprockRimCliffGate = evaluateHermiteSmoothStep(0.755, 0.790, combinedWallCoordinate) *
                                       (1.0 - evaluateHermiteSmoothStep(0.895, 0.945, combinedWallCoordinate));
    const double supaiRiserOneGate = evaluateHermiteSmoothStep(0.515, 0.535, combinedWallCoordinate) *
                                     (1.0 - evaluateHermiteSmoothStep(0.562, 0.585, combinedWallCoordinate));
    const double supaiRiserTwoGate = evaluateHermiteSmoothStep(0.620, 0.640, combinedWallCoordinate) *
                                     (1.0 - evaluateHermiteSmoothStep(0.668, 0.690, combinedWallCoordinate));
    const double supaiRiserThreeGate = evaluateHermiteSmoothStep(0.722, 0.742, combinedWallCoordinate) *
                                       (1.0 - evaluateHermiteSmoothStep(0.768, 0.790, combinedWallCoordinate));
    const double supaiCliffGate = std::max({supaiRiserOneGate, supaiRiserTwoGate, supaiRiserThreeGate});
    const double redwallCliffGate = evaluateHermiteSmoothStep(0.355, 0.382, combinedWallCoordinate) *
                                    (1.0 - evaluateHermiteSmoothStep(0.452, 0.485, combinedWallCoordinate));
    const double basalBrinkGate = evaluateHermiteSmoothStep(0.115, 0.145, combinedWallCoordinate) *
                                  (1.0 - evaluateHermiteSmoothStep(0.172, 0.200, combinedWallCoordinate));
    const double cliffTierFocus = std::clamp(
        0.14 + 0.86 * std::max({caprockRimCliffGate, supaiCliffGate, redwallCliffGate, basalBrinkGate}), 0.0, 1.0);

    double fluteIncisionSignal = 0.0;
    if (nyquistAlcove > 1.0e-4) {
        const double alcoveRidge =
            evaluateSharpRidgedOctave(sphereSurfaceMeters, frames[4U], 86.0, 1.85, seed ^ 0x414C435631ULL);
        // Concave inward-scalloping alcoves between proud cliff promontories.
        const double scallopShape = (alcoveRidge - 0.38) - 0.32 * (1.0 - alcoveRidge) * (1.0 - alcoveRidge);
        wallDelta += 0.044 * nyquistAlcove * cliffTierFocus * scallopShape;
        reEntrantDriver += 0.32 * (1.0 - alcoveRidge) * nyquistAlcove;
        fluteIncisionSignal += 0.40 * nyquistAlcove * evaluateHermiteSmoothStep(0.42, 0.86, 1.0 - alcoveRidge);
    }
    if (nyquistFluteMedium > 1.0e-4) {
        const double jointSetOne =
            evaluateSharpRidgedOctave(sphereSurfaceMeters, frames[1U], 46.0, 2.05, seed ^ 0x464C555431ULL);
        const double jointSetTwo =
            evaluateSharpRidgedOctave(sphereSurfaceMeters, frames[3U], 42.0, 2.05, seed ^ 0x464C555432ULL);
        const double jointNotch = std::min(jointSetOne, jointSetTwo);
        wallDelta += 0.026 * nyquistFluteMedium * cliffTierFocus * (jointNotch - 0.34);
        fluteIncisionSignal += 0.42 * nyquistFluteMedium * evaluateHermiteSmoothStep(0.48, 0.88, 1.0 - jointNotch);
    }
    if (nyquistFluteFine > 1.0e-4) {
        const double fineFlute =
            evaluateSharpRidgedOctave(sphereSurfaceMeters, frames[5U], 22.0, 2.10, seed ^ 0x464C555433ULL);
        wallDelta += 0.012 * nyquistFluteFine * cliffTierFocus * (fineFlute - 0.36);
        fluteIncisionSignal += 0.24 * nyquistFluteFine * evaluateHermiteSmoothStep(0.50, 0.90, 1.0 - fineFlute);
    }

    const double flutedWall = std::clamp(combinedWallCoordinate + wallDelta * wallPerturbationMask, 0.0, 1.5);
    const double alcoveReEntrantMask = std::clamp(evaluateHermiteSmoothStep(0.28, 0.86, reEntrantDriver), 0.0, 1.0);

    // 3. Coalescing conical talus/debris fans spilling out of cliff re-entrants onto the broad Bright Angel shale
    //    bench (u: 0.18..0.39) and middle Supai terrace shelves (u: 0.45..0.55).
    const double nyquistTalusCoarse = evaluateWavelengthNyquistWeight(140.0, horizontalFilterWidthMeters);
    const double nyquistTalusFine = evaluateWavelengthNyquistWeight(52.0, horizontalFilterWidthMeters);
    double talusDepositMeters = 0.0;
    double talusFanWeight = 0.0;
    if (nyquistTalusCoarse > 1.0e-4 && flutedWall > 0.175 && flutedWall < 0.76) {
        const double fanLobeCoarse =
            0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 140.0, seed ^ 0x54414C4631ULL);
        const double fanLobeFine =
            nyquistTalusFine > 1.0e-4
                ? (0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 52.0, seed ^ 0x54414C4632ULL))
                : 0.5;
        const double fanCoalescence =
            std::clamp(0.45 * alcoveReEntrantMask + 0.38 * fanLobeCoarse + 0.17 * fanLobeFine, 0.0, 1.0);

        // Redwall cliff-foot apron: thickest at the precipice base (u ~ 0.355), tapering smoothly down to u ~ 0.185.
        const double redwallApronRunout = evaluateHermiteSmoothStep(0.185, 0.355, flutedWall) *
                                          (1.0 - evaluateHermiteSmoothStep(0.362, 0.408, flutedWall));
        // Upper Supai ledge-base talus cones banking below the first and second redbed cliff risers.
        const double supaiApronOne = evaluateHermiteSmoothStep(0.452, 0.525, flutedWall) *
                                     (1.0 - evaluateHermiteSmoothStep(0.530, 0.558, flutedWall));
        const double supaiApronTwo = evaluateHermiteSmoothStep(0.562, 0.630, flutedWall) *
                                     (1.0 - evaluateHermiteSmoothStep(0.635, 0.662, flutedWall));
        const double supaiApronRunout = std::max(supaiApronOne, supaiApronTwo);

        const double fanShape = fanCoalescence * (0.45 + 0.55 * fanCoalescence);
        talusDepositMeters =
            vigor * nyquistTalusCoarse * (38.0 * redwallApronRunout + 13.5 * supaiApronRunout) * fanShape;
        talusFanWeight = std::clamp(nyquistTalusCoarse * std::max(redwallApronRunout, 0.72 * supaiApronRunout) *
                                        evaluateHermiteSmoothStep(0.22, 0.78, fanCoalescence),
                                    0.0, 1.0);
    }

    output.wallCoordinateDelta = wallDelta * wallPerturbationMask;
    output.talusFanDepositMeters = talusDepositMeters;
    output.talusFanWeight = talusFanWeight;
    output.verticalFluteMask = std::clamp(fluteIncisionSignal * cliffTierFocus, 0.0, 1.0);
    output.alcoveReEntrantMask = alcoveReEntrantMask;
    return output;
}

} // namespace derivean::engine::terrainArchetypes::detail
