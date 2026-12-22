#pragma once

#include "vector/schema/Vector3Double.hpp"

#include <vector>

namespace derivean::simulation::columnMantle {

// Reusable scratch buffers for strictly conservative upper-mantle thermal energy transport.
// Completely overwritten on every transportMantleThermalEnergy call (zero cross-run state leakage).
struct MantleTransportWorkspace {
    std::vector<double> chunkVelocitySquaredSums;
    std::vector<double> chunkSolidAngleSums;
    std::vector<double> chunkSurfaceTemperatureSums;
    std::vector<double> chunkMantleMassSums;
    std::vector<double> chunkMantleEnergySums;
    std::vector<double> chunkSurfaceAreaSums;
    std::vector<core::Vector3Double> plateVelocityVectorsMetersPerSecond;
    std::vector<double> specificEnthalpyJoulesPerKilogram;
    std::vector<double> edgeMantleFluxSquareMetersPerSecond;
    std::vector<double> edgePlateFluxSquareMetersPerSecond;
    std::vector<double> edgeAdvectionMassRateKilogramsPerSecond;
    std::vector<double> edgeMassExchangeKilograms;
    std::vector<double> edgeEnergyFluxJoules;
    std::vector<double> cellMantleDivergencePerSecond;
    std::vector<double> cellPlateDivergencePerSecond;
    std::vector<double> cellMaximumAdvectiveRatePerSecond;
    std::vector<double> cellAdvectionFluxScale;
    std::vector<double> cellVerticalReturnMassKilograms;
    std::vector<double> cellRawSourceEnergyDeltaJoules;
    std::vector<double> cellMassWeightsSquareMeters;
    std::vector<double> enthalpyAnomalyInputJoulesPerKilogram;
    std::vector<double> diffusedEnthalpyAnomalyJoulesPerKilogram;
    std::vector<double> chunkMaximumAdvectiveRate;
    std::vector<double> chunkDownwellingMassSums;
    std::vector<double> chunkDownwellingEnthalpyAnomalySums;
    std::vector<double> chunkRawSourceEnergySums;
    std::vector<double> chunkMaximumAbsoluteRawSource;
    std::vector<double> chunkMinimumPositivityScale;
    std::vector<double> chunkMaximumAbsoluteAnomaly;
};

} // namespace derivean::simulation::columnMantle
