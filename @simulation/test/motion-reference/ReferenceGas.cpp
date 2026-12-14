#include "motion-reference/ReferenceGas.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "motion-reference/ExactMotion.hpp"
#include <cmath>

namespace derivean::simulation::test::motionReference {
// A calorically perfect gas (Grosheintz-Laval and Käppeli, Eq. 2.3). No spatial profile or clock.
std::expected<motion::MotionMaterial, motion::MotionError> recoverReferenceGas(const world::MaterialFields& fields,
                                                                               std::stop_token cancellation) {
    motion::MotionMaterial result;
    result.states.reserve(fields.extents.size());
    result.soundSpeedMetersPerSecond.reserve(fields.extents.size());
    for (std::uint32_t point = 0; point < fields.extents.size(); ++point) {
        if (cancellation.stop_requested()) {
            return std::unexpected(motion::MotionError{"Reference gas recovery cancelled", point});
        }
        const auto properties = world::pointProperties(fields, point);
        const double energyJoules = fields.internalEnergyJoules.at(point);
        const double pressurePascals = (heatCapacityRatio - 1) * energyJoules / properties.volumeCubicMeters;
        const double speedMetersPerSecond =
            std::sqrt(heatCapacityRatio * pressurePascals / properties.densityKilogramsPerCubicMeter);
        // The caloric scale defines temperature and entropy units only. No condensed phases.
        constexpr double heatCapacityJoulesPerKilogramKelvin = 1000;
        const double temperatureKelvin = energyJoules / properties.massKilograms / heatCapacityJoulesPerKilogramKelvin;
        const double specificEntropy = heatCapacityJoulesPerKilogramKelvin *
                                       (std::log(temperatureKelvin) -
                                        (heatCapacityRatio - 1) * std::log(properties.densityKilogramsPerCubicMeter));
        if (!(pressurePascals > 0 && speedMetersPerSecond > 0 && temperatureKelvin > 0) ||
            !std::isfinite(speedMetersPerSecond) || !std::isfinite(specificEntropy)) {
            return std::unexpected(motion::MotionError{"Nonphysical reference gas state", point});
        }
        result.states.push_back({thermodynamics::EvaluationPurpose::occupiedVolume,
                                 pressurePascals,
                                 temperatureKelvin,
                                 properties.densityKilogramsPerCubicMeter,
                                 properties.volumeCubicMeters,
                                 energyJoules,
                                 specificEntropy,
                                 {}});
        result.soundSpeedMetersPerSecond.push_back(speedMetersPerSecond);
    }
    return result;
}
} // namespace derivean::simulation::test::motionReference
