#pragma once
#include "thermodynamics/schema/ComponentEquilibrium.hpp"
#include "thermodynamics/schema/EvaluationPurpose.hpp"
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
    // A pressure where two solid limits meet the melting branch at one temperature.
    std::optional<double> solidusIntersectionPascals{};
};
} // namespace derivean::simulation::thermodynamics
