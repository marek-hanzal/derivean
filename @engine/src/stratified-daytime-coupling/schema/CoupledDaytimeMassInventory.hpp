#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/schema/StratifiedVolumeMassInventory.hpp"

#include <array>

namespace derivean::engine::stratifiedDaytimeCoupling {

// Exact Neumaier-compensated SI mass inventory combining StratifiedMatterVolume and its
// coupled SurfaceFlowState across solid, per-row carrier fluid, dissolved solute, and total pools.
struct CoupledDaytimeMassInventory {
    stratifiedContinuum::StratifiedVolumeMassInventory stratifiedInventory{};
    std::array<double, stratifiedContinuum::maximumCarrierFluidRows> stratifiedCarrierFluidMassByRowKilograms{};
    double surfaceFlowMobileFluidMassKilograms = 0.0;
    std::array<double, stratifiedContinuum::maximumCarrierFluidRows> surfaceFlowMobileFluidMassByRowKilograms{};
    double surfaceFlowAccretedSolidMassKilograms = 0.0;
    std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount> surfaceFlowSoluteMassKilograms{};

    double totalCoupledSolidMassKilograms = 0.0;
    double totalCoupledFluidMassKilograms = 0.0;
    std::array<double, stratifiedContinuum::maximumCarrierFluidRows> totalCoupledFluidMassByRowKilograms{};
    std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount> totalCoupledSoluteMassKilograms{};
    double totalCoupledSystemMassKilograms = 0.0;
    bool hasInvalidCarrierFluidRowIndex = false;
};

} // namespace derivean::engine::stratifiedDaytimeCoupling
