#pragma once

#include "matter/fn/SpeciesInventoryOperations.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"

#include <array>
#include <cstddef>
#include <expected>
#include <span>
#include <string>
#include <string_view>

namespace derivean::simulation::crustalTectonics {

struct TectonicsConservationAudit {
    double maximumSpeciesMassRelativeError = 0.0;
    double netInternalEnergyChangeJoules = 0.0;
    double energyBalanceResidualJoules = 0.0;
    double energyToleranceJoules = 0.0;
};

[[nodiscard]] inline std::size_t collectExternalImpactorFamilyMassDeltas(
    double metallicMassKilograms, double silicateMassKilograms, double volatileMassKilograms,
    double hydrousMassKilograms, std::array<matter::ExternalFamilyMassDelta, 4U>& deltasOut) noexcept {
    std::size_t count = 0U;
    if (metallicMassKilograms > 0.0) {
        deltasOut[count++] = {thermodynamics::metallicChemicalFamily, metallicMassKilograms};
    }
    if (silicateMassKilograms > 0.0) {
        deltasOut[count++] = {thermodynamics::silicateChemicalFamily, silicateMassKilograms};
    }
    if (volatileMassKilograms > 0.0) {
        deltasOut[count++] = {thermodynamics::volatileChemicalFamily, volatileMassKilograms};
    }
    if (hydrousMassKilograms > 0.0) {
        deltasOut[count++] = {thermodynamics::hydrousChemicalFamily, hydrousMassKilograms};
    }
    return count;
}

// Verifies global conserved-chemical-family mass conservation and coupled first-law internal energy balance
// across any conservative planetary transport or petrologic stage, accounting explicitly for any declared
// external bolide mass ingress.
[[nodiscard]] std::expected<TectonicsConservationAudit, std::string> verifyTectonicsConservation(
    std::string_view stageName, const world::MaterialFields& beforeFields, const world::MaterialFields& afterFields,
    std::span<const thermodynamics::ComponentLaw> laws, double expectedEnergyChangeJoules, double energyFluxScaleJoules,
    double speciesRelativeTolerance, double energyRelativeTolerance,
    std::span<const matter::ExternalFamilyMassDelta> externalFamilyMassDeltas = {});

} // namespace derivean::simulation::crustalTectonics
