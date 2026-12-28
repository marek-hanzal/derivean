#pragma once

#include "column-stratigraphy/fn/ColumnStratigraphyAdvection.hpp"

#include <array>
#include <cstdint>

namespace derivean::simulation::columnTectonics {

// Per-cell accumulated canonical antisymmetric edge transfer totals gathered in Pass 4 before column state commit.
struct CellAdvectionTransferTotals {
    static constexpr std::size_t maximumIncomingStratigraphyContributions = 12U;

    double basaltDeltaKilograms = 0.0;
    double felsicDeltaKilograms = 0.0;
    double surfaceIronDeltaKilograms = 0.0;
    double mantleDeltaKilograms = 0.0;
    double crustEnergyDeltaJoules = 0.0;
    double mantleEnergyDeltaJoules = 0.0;
    double keelVolumeDeltaCubicMeters = 0.0;
    double ageMassDeltaKilogramSeconds = 0.0;
    double relaxedInflowWeightedDifference = 0.0;
    double totalRelaxedInflowAreaSquareMeters = 0.0;
    double edgeSubductedBasaltMassKilograms = 0.0;
    double edgeSubductedVeneerFelsicMassKilograms = 0.0;
    double edgeSubductedSurfaceIronMassKilograms = 0.0;
    double edgeSubductedAreaSquareMeters = 0.0;
    double outgoingBasaltAdvectKilograms = 0.0;
    double outgoingFelsicAdvectKilograms = 0.0;
    double outgoingIronAdvectKilograms = 0.0;
    double outgoingSilicateAdvectKilograms = 0.0;
    double outgoingOffscrapedFelsicKilograms = 0.0;
    double outgoingSpreadFelsicKilograms = 0.0;
    double incomingSpreadFelsicKilograms = 0.0;
    double maximumIncidentRiftOpeningFactor = 0.0;
    double coarseSiliciclasticDeltaKilograms = 0.0;
    double fineSiliciclasticDeltaKilograms = 0.0;
    double soilRegolithDeltaKilograms = 0.0;
    double vegetationCarbonDeltaKilograms = 0.0;
    double crustCarbonateDeltaKilograms = 0.0;
    double biogenicCarbonateDeltaKilograms = 0.0;
    double lithificationSedimentDeltaKilograms = 0.0;
    double evaporiteVolumeDeltaCubicMeters = 0.0;
    double maficEdificeVolumeDeltaCubicMeters = 0.0;
    double felsicEdificeVolumeDeltaCubicMeters = 0.0;
    double glacialErosionVolumeDeltaCubicMeters = 0.0;
    double lithosphereSquaredAreaDeltaCubicMetersSquared = 0.0;
    double totalLithosphereInflowAreaSquareMeters = 0.0;
    double netOutflowAreaSquareMeters = 0.0;
    double damageAdvectionAreaSumSquareMeters = 0.0;
    double minimumNeighborDamage = 0.0;
    double maximumNeighborDamage = 0.0;
    double fabricAdvectionAreaSumSquareMeters = 0.0;
    double minimumNeighborFabric = 0.0;
    double maximumNeighborFabric = 0.0;
    std::array<columnStratigraphy::IncomingAdvectedStackContribution, maximumIncomingStratigraphyContributions>
        incomingStratigraphyContributions{};
    std::uint8_t incomingStratigraphyContributionCount = 0U;
};

} // namespace derivean::simulation::columnTectonics
