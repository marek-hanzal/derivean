#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"

#include <array>

namespace derivean::engine::stratifiedContinuum {

// Signed SI mass fluxes crossing the open boundary of a StratifiedMatterVolume during one evolution step
// or accumulated over its lifetime. Positive inflow adds mass to the volume; positive outflow removes mass.
struct StratifiedVolumeBoundaryFluxes {
    double rechargeInflowCarrierFluidMassKilograms = 0.0;
    std::array<double, maximumReactiveSoluteSpeciesCount> rechargeInflowSoluteMassKilograms{};
    double seepageOutflowCarrierFluidMassKilograms = 0.0;
    std::array<double, maximumReactiveSoluteSpeciesCount> seepageOutflowSoluteMassKilograms{};
    double evaporatedCarrierFluidMassKilograms = 0.0;
    double weatheredExportSolidMassKilograms = 0.0;
    double weatheredExportCarrierFluidMassKilograms = 0.0;
    std::array<double, maximumReactiveSoluteSpeciesCount> weatheredExportSoluteMassKilograms{};
};

} // namespace derivean::engine::stratifiedContinuum
