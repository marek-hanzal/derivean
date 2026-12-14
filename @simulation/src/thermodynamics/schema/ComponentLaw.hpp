#pragma once
#include "thermodynamics/schema/ComponentEquilibrium.hpp"
#include "thermodynamics/schema/EvaluationPurpose.hpp"
#include "thermodynamics/schema/TemperatureRange.hpp"
#include "thermodynamics/schema/ThermodynamicError.hpp"
#include <cstdint>
#include <expected>

namespace derivean::simulation::thermodynamics {
struct ComponentLaw {
    std::uint32_t component;
    double minimumPressurePascals;
    double maximumPressurePascals;
    double minimumSpecificInternalEnergyJoulesPerKilogram;
    std::expected<TemperatureRange, ThermodynamicError> (*temperatureRange)(double pressurePascals,
                                                                            EvaluationPurpose purpose);
    std::expected<ComponentEquilibrium, ThermodynamicError> (*evaluate)(double pressurePascals,
                                                                        double temperatureKelvin,
                                                                        EvaluationPurpose purpose);
};
} // namespace derivean::simulation::thermodynamics
