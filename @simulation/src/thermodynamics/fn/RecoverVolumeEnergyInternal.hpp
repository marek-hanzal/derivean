#pragma once

#include "thermodynamics/fn/MixtureComposition.hpp"
#include "thermodynamics/schema/BoundComposition.hpp"
#include "thermodynamics/schema/ThermodynamicError.hpp"

#include <expected>
#include <utility>

namespace derivean::simulation::thermodynamics::detail {

[[nodiscard]] ThermodynamicError makePressureLimitError(const BoundComposition& composition,
                                                        double targetVolumeCubicMeters);

[[nodiscard]] std::expected<std::pair<double, double>, ThermodynamicError> refineCanonicalDyadicRoot(
    const BoundComposition& composition, double estimatePressurePascals, double localDerivativeCubicMetersPerPascal,
    double targetVolumeCubicMeters, double internalEnergyJoules);

[[nodiscard]] std::expected<std::pair<double, double>, ThermodynamicError>
solveBracketedCanonicalPressureAndTemperature(const BoundComposition& composition, double lowerPressurePascals,
                                              double upperPressurePascals, double initialPressurePascals,
                                              const VolumeTemperatureDerivative& initialEvaluation,
                                              double targetVolumeCubicMeters, double internalEnergyJoules);

[[nodiscard]] std::expected<std::pair<double, double>, ThermodynamicError> solveWarmStartPressureAndTemperature(
    const BoundComposition& composition, double warmStartPressurePascals, double volumeCubicMeters,
    double internalEnergyJoules);

} // namespace derivean::simulation::thermodynamics::detail
