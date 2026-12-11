#pragma once

#include "crust-evolution/schema/CrustEdgeTransportPlan.hpp"

#include <cstdint>
#include <vector>

namespace derivean::simulation::crustEvolution {

// Reusable per-subcycle finite-volume scratch buffers eliminating heap churn across CFL subcycles.
struct CrustSubcycleWorkspace {
    std::vector<CrustEdgeTransportPlan> edgePlans;
    std::vector<std::uint32_t> activeBoundaryEdgeIndices;
    std::vector<double> cellTotalOutflowArea;
    std::vector<double> edgeFirstStokesFluxRate;
    std::vector<double> edgeSecondStokesFluxRate;
    std::vector<double> donorScales;
    std::vector<double> basaltDeltaKilograms;
    std::vector<double> continentalDeltaKilograms;
    std::vector<double> sedimentDeltaKilograms;
    std::vector<double> ageMassDeltaKilogramsSeconds;
    std::vector<double> plateThermalAgeAreaDeltaSquareMetersSeconds;
    std::vector<double> plateThermalAreaDeltaSquareMeters;
    std::vector<double> arcAddedKilograms;
    std::vector<double> orogenicContinentalDeltaKilograms;
    std::vector<double> remainingErosionBudgetKilograms;
    std::vector<double> crustEnthalpyDeltaJoules;
    std::vector<double> basaltRadiogenicDeltaKilograms;
    std::vector<double> continentalRadiogenicDeltaKilograms;
    std::vector<double> sedimentRadiogenicDeltaKilograms;
    std::vector<double> upperMantleMassDeltaKilograms;
    std::vector<double> upperMantleEnthalpyDeltaJoules;
    std::vector<double> upperMantleRadiogenicDeltaKilograms;
    std::vector<double> slabCoolingDeltaJoules;
    std::vector<double> upperSpecificEnthalpy;
    std::vector<double> upperSpecificRadiogenic;
    std::vector<double> crustSpecificEnthalpy;
    std::vector<double> basaltSpecificRadiogenic;
    std::vector<double> continentalSpecificRadiogenic;
    std::vector<double> sedimentSpecificRadiogenic;
    std::vector<double> remainingUpperRadiogenicBudgetKilograms;
    std::vector<double> stepHotspotAddedKilograms;
    std::vector<double> stepArcAddedKilograms;
    std::vector<double> stepOrogenicContinentalDeltaKilograms;
    std::vector<double> stepSlabCoolingJoules;
    std::vector<double> stepEdgeSubductedBasaltKilograms;
    std::vector<double> stepEdgeArcFelsicKilograms;
    std::vector<std::int8_t> stepEdgeFluxSubductingSide;
    std::vector<std::uint8_t> stepEdgeFluxPolarityMixed;
};

} // namespace derivean::simulation::crustEvolution
