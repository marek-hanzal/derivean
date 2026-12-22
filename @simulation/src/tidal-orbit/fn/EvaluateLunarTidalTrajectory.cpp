#include "tidal-orbit/fn/EvaluateLunarTidalTrajectory.hpp"

#include "tidal-orbit/fn/ComputeTidalDistanceRootPowerFactor.hpp"

namespace derivean::simulation::astronomy {

LunarTidalTrajectory evaluateLunarTidalTrajectory(
    const doubleDouble::DoubleDoubleValue& referenceLunarMeanMotion,
    const doubleDouble::DoubleDoubleValue& beginningDistanceRoot,
    const doubleDouble::DoubleDoubleValue& endingDistanceRoot,
    const doubleDouble::DoubleDoubleValue& floorDurationSeconds,
    const doubleDouble::DoubleDoubleValue& varyingDurationSeconds, bool backwards,
    const doubleDouble::DoubleDoubleValue& lockedDurationSeconds) noexcept {
    using namespace doubleDouble;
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
