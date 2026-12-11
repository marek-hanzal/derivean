#pragma once

#include <span>

namespace derivean::simulation::crustEvolution {

// Mutable per-subcycle thermal & per-lithology radiogenic exchange delta views shared across advection, subduction,
// spreading, ridge extraction, hotspot volcanism, and delamination so every transfer is zero-sum across reservoirs.
struct CrustThermalExchangeBuffers {
    bool enabled = false;
    std::span<const double> upperSpecificEnthalpy;
    std::span<const double> upperSpecificRadiogenic;
    std::span<const double> crustSpecificEnthalpy;
    std::span<const double> basaltSpecificRadiogenic;
    std::span<const double> continentalSpecificRadiogenic;
    std::span<const double> sedimentSpecificRadiogenic;
    std::span<double> remainingUpperRadiogenicBudgetKilograms;
    std::span<double> crustEnthalpyDeltaJoules;
    std::span<double> basaltRadiogenicDeltaKilograms;
    std::span<double> continentalRadiogenicDeltaKilograms;
    std::span<double> sedimentRadiogenicDeltaKilograms;
    std::span<double> upperMantleMassDeltaKilograms;
    std::span<double> upperMantleEnthalpyDeltaJoules;
    std::span<double> upperMantleRadiogenicDeltaKilograms;
    std::span<double> slabCoolingDeltaJoules;
};

} // namespace derivean::simulation::crustEvolution
