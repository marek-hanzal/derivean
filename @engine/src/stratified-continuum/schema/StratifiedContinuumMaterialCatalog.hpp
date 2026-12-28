#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/schema/CarrierFluidPropertyRow.hpp"
#include "stratified-continuum/schema/ReactiveSoluteSpeciesRow.hpp"
#include "stratified-continuum/schema/SolidMatrixPropertyRow.hpp"

#include <array>
#include <cstdint>

namespace derivean::engine::stratifiedContinuum {

// Data-driven property table shared across all porous continuum laws without per-material code branches.
struct StratifiedContinuumMaterialCatalog {
    std::array<SolidMatrixPropertyRow, maximumSolidMaterialRows> solidMaterialRows{};
    std::uint32_t activeSolidMaterialRowCount = 0U;

    std::array<CarrierFluidPropertyRow, maximumCarrierFluidRows> carrierFluidRows{};
    std::uint32_t activeCarrierFluidRowCount = 0U;

    std::array<ReactiveSoluteSpeciesRow, maximumReactiveSoluteSpeciesCount> reactiveSoluteSpeciesRows{};
    std::uint32_t activeReactiveSoluteSpeciesCount = 0U;

    double surfaceGravityMetersPerSecondSquared = standardSurfaceGravityMetersPerSecondSquared;
    double atmosphericPressureMegapascals = standardAtmosphericPressureMegapascals;
};

} // namespace derivean::engine::stratifiedContinuum
