#pragma once

#include "vector/schema/Vector3Double.hpp"

#include <cstdint>
#include <vector>

namespace derivean::simulation::columnMantle {

// Reusable scratch buffers for strictly conservative local upper-mantle thermal energy transport.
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
    std::vector<double> edgePlateConvergenceAreaRateSquareMetersPerSecond;
    std::vector<double> edgePlateSpeedPerimeterScaleSquareMetersPerSecond;
    std::vector<double> edgeMantleMassRateKilogramsPerSecond;
    std::vector<double> edgePlateCouetteMassRateKilogramsPerSecond;
    std::vector<double> edgeMantleMassExchangeKilograms;
    std::vector<double> edgeAdvectionMassExchangeKilograms;
    std::vector<double> edgeEnergyFluxJoules;
    std::vector<double> cellMantleDivergencePerSecond;
    std::vector<double> cellPlateDivergencePerSecond;
    std::vector<double> cellPlateConvergencePerSecond;
    std::vector<double> cellMaximumAdvectiveRatePerSecond;
    std::vector<double> cellAdvectionFluxScale;
    std::vector<double> cellEnergyDeltaJoules;
    std::vector<double> cellEnergyPositivityScale;
    std::vector<double> cellOverturningCoolingScale;
    std::vector<double> cellInsulatingLidBlanketingFactor;
    std::vector<double> cellBoundaryLayerSourceSpecificEnthalpy;
    std::vector<double> cellBoundaryLayerPotentialSpecificEnthalpy;
    std::vector<double> cellMassWeightsSquareMeters;
    std::vector<double> enthalpyAnomalyInputJoulesPerKilogram;
    std::vector<double> diffusedEnthalpyAnomalyJoulesPerKilogram;
    std::vector<double> chunkMaximumAdvectiveRate;
    std::vector<double> chunkMaximumAbsoluteBoundarySource;
    std::vector<double> chunkMaximumAbsoluteAnomaly;
    std::vector<std::uint8_t> chunkNeedsPositivityLimiting;
};

} // namespace derivean::simulation::columnMantle
