#pragma once

#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"

#include <expected>
#include <span>
#include <string>
#include <string_view>

namespace derivean::simulation::crustalTectonics {

struct TectonicsConservationAudit {
    double maximumSpeciesMassRelativeError = 0.0;
    double netInternalEnergyChangeJoules = 0.0;
    double energyBalanceResidualJoules = 0.0;
};

// Verifies global conserved-chemical-family mass conservation and coupled first-law internal energy balance
// across any conservative planetary transport or petrologic stage.
[[nodiscard]] std::expected<TectonicsConservationAudit, std::string> verifyTectonicsConservation(
    std::string_view stageName, const world::MaterialFields& beforeFields, const world::MaterialFields& afterFields,
    std::span<const thermodynamics::ComponentLaw> laws, double expectedEnergyChangeJoules, double energyFluxScaleJoules,
    double speciesRelativeTolerance, double energyRelativeTolerance);

} // namespace derivean::simulation::crustalTectonics
