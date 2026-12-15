#pragma once
#include "thermodynamics/schema/ComponentEquilibrium.hpp"
#include "thermodynamics/schema/EvaluationPurpose.hpp"
#include "thermodynamics/schema/MaterialEquationOfState.hpp"
#include "thermodynamics/schema/TemperatureRange.hpp"
#include "thermodynamics/schema/ThermodynamicError.hpp"
#include <cstdint>
#include <expected>
#include <optional>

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
    // Retained for schema compatibility; smooth melting bands have no solidus triple intersection.
    std::optional<double> solidusIntersectionPascals{};
    MaterialEquationOfState equationOfState{};
};
} // namespace derivean::simulation::thermodynamics
