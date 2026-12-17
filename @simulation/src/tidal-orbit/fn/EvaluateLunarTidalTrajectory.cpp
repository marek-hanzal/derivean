#include "tidal-orbit/fn/EvaluateLunarTidalTrajectory.hpp"

#include "tidal-orbit/fn/ComputeTidalDistanceRootPowerFactor.hpp"

namespace derivean::simulation::astronomy {

LunarTidalTrajectory evaluateLunarTidalTrajectory(const DoubleDoubleValue& referenceLunarMeanMotion,
                                                  const DoubleDoubleValue& beginningDistanceRoot,
                                                  const DoubleDoubleValue& endingDistanceRoot,
                                                  const DoubleDoubleValue& floorDurationSeconds,
                                                  const DoubleDoubleValue& varyingDurationSeconds, bool backwards,
                                                  const DoubleDoubleValue& lockedDurationSeconds) noexcept {
    const auto beginningRootCubed =
        multiplyDoubleDouble(multiplyDoubleDouble(beginningDistanceRoot, beginningDistanceRoot), beginningDistanceRoot);
    const auto endingRootCubed =
        multiplyDoubleDouble(multiplyDoubleDouble(endingDistanceRoot, endingDistanceRoot), endingDistanceRoot);
    const auto startingLunarRate = divideDoubleDouble(referenceLunarMeanMotion, beginningRootCubed);
    const auto endingLunarRate = divideDoubleDouble(referenceLunarMeanMotion, endingRootCubed);

    const auto lunarAdvance = addDoubleDouble(
        addDoubleDouble(multiplyDoubleDouble(startingLunarRate, floorDurationSeconds),
                        multiplyDoubleDouble(
                            multiplyDoubleDouble(endingLunarRate, computeTidalDistanceRootPowerFactor(
                                                                      beginningDistanceRoot, endingDistanceRoot, -3)),
                            varyingDurationSeconds)),
        multiplyDoubleDouble(endingLunarRate, lockedDurationSeconds));
    // The solar perturbation's nodal and apsidal rates scale as n_sun^2 / n_moon.
    // The equivalent time integrates the inverse lunar mean-motion ratio (Murray & Dermott).
    const auto precessionSeconds = addDoubleDouble(
        addDoubleDouble(multiplyDoubleDouble(beginningRootCubed, floorDurationSeconds),
                        multiplyDoubleDouble(
                            multiplyDoubleDouble(endingRootCubed, computeTidalDistanceRootPowerFactor(
                                                                      beginningDistanceRoot, endingDistanceRoot, 3)),
                            varyingDurationSeconds)),
        multiplyDoubleDouble(endingRootCubed, lockedDurationSeconds));
    return {
        backwards ? negateDoubleDouble(lunarAdvance) : lunarAdvance,
        backwards ? negateDoubleDouble(precessionSeconds) : precessionSeconds,
        toDoubleValue(backwards ? startingLunarRate : endingLunarRate),
    };
}

} // namespace derivean::simulation::astronomy
