#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"

#include <array>

namespace derivean::engine::stratifiedDaytimeCoupling {

// Complete signed SI external mass flux ledger crossing the combined boundary of a
// StratifiedMatterVolume and its coupled SurfaceFlowState during one DayTime step.
// Positive inflow adds mass to the coupled system; positive outflow/export removes mass.
struct CoupledDaytimeBoundaryFluxes {
    double rainfallInflowCarrierFluidMassKilograms = 0.0;
    std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount> rainfallInflowSoluteMassKilograms{};

    double uncoupledSurfaceRunoffFluidMassKilograms = 0.0;
    std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>
        uncoupledSurfaceRunoffSoluteMassKilograms{};

    double externalSeepageOutflowFluidMassKilograms = 0.0;
    std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>
        externalSeepageOutflowSoluteMassKilograms{};

    double evaporatedCarrierFluidMassKilograms = 0.0;

    double weatheredExportSolidMassKilograms = 0.0;
    double weatheredExportCarrierFluidMassKilograms = 0.0;
    std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount> weatheredExportSoluteMassKilograms{};

    double landslideExportSolidMassKilograms = 0.0;
    double landslideExportCarrierFluidMassKilograms = 0.0;
    std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount> landslideExportSoluteMassKilograms{};

    double aeolianExportSolidMassKilograms = 0.0;
    double aeolianExportCarrierFluidMassKilograms = 0.0;
    std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount> aeolianExportSoluteMassKilograms{};

    double impactorEscapeSolidMassKilograms = 0.0;
    double impactorEscapeCarrierFluidMassKilograms = 0.0;
    std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount> impactorEscapeSoluteMassKilograms{};

    double ballisticExportSolidMassKilograms = 0.0;
    double ballisticExportCarrierFluidMassKilograms = 0.0;
    std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount> ballisticExportSoluteMassKilograms{};

    double continuumRechargeInflowCarrierFluidMassKilograms = 0.0;
    std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>
        continuumRechargeInflowSoluteMassKilograms{};

    // Positive means net inflow into the surface-flow domain across open boundaries.
    double surfaceFlowOpenBoundaryFluidMassKilograms = 0.0;
    std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>
        surfaceFlowOpenBoundarySoluteMassKilograms{};
};

} // namespace derivean::engine::stratifiedDaytimeCoupling
