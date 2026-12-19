#pragma once

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnTectonics {

// Strictly conservative Bird (1991) / McKenzie et al. (2000) lower-crustal Poiseuille gravitational spreading of hot
// thickened felsic orogens using Arrhenian Moho-temperature viscosity, with compensating mantle return flow.
inline void accumulateLowerCrustalSpreadingFluxes(const planetColumns::PlanetColumns& columns, double substepDuration,
                                                  std::vector<double>& edgeRawSpreadMass,
                                                  std::vector<double>& cellOutgoingSpreadMass,
                                                  std::vector<double>& cellIncomingSpreadMass,
                                                  std::span<double> felsicDelta, std::span<double> mantleDelta,
                                                  std::span<double> crustEnergyDelta,
                                                  std::span<double> mantleEnergyDelta) {
    const auto& grid = *columns.grid;
    const std::size_t edgeCount = columns.edgeCount();
    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    const double felsicBuoyancyDensity = (mantleDensity - felsicDensity) * (felsicDensity / mantleDensity);

    std::fill(edgeRawSpreadMass.begin(), edgeRawSpreadMass.end(), 0.0);
    std::fill(cellOutgoingSpreadMass.begin(), cellOutgoingSpreadMass.end(), 0.0);
    std::fill(cellIncomingSpreadMass.begin(), cellIncomingSpreadMass.end(), 0.0);

    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const std::uint32_t first = edge.firstCellIndex;
        const std::uint32_t second = edge.secondCellIndex;
        const double firstFelsic = columns.felsicThicknessMeters[first];
        const double secondFelsic = columns.felsicThicknessMeters[second];
        const double felsicDifference = firstFelsic - secondFelsic;
        if (!(std::abs(felsicDifference) > 1.0)) {
            continue;
        }
        const std::uint32_t donor = felsicDifference > 0.0 ? first : second;
        const std::uint32_t receiver = felsicDifference > 0.0 ? second : first;
        const double donorFelsic = columns.felsicThicknessMeters[donor];
        const double receiverFelsic = columns.felsicThicknessMeters[receiver];
        // Confine lower-crustal ductile extrusion strictly to continental crust (McKenzie et al. 2000; Bird 1991)
        // and only when donor crustal GPE exceeds its integrated Molnar & Lyon-Caen (1988) brittle support force F_b.
        if (!(receiverFelsic > 10.0) || !(donorFelsic > 1000.0)) {
            continue;
        }
        const auto donorSupport = planetColumns::computeContinentalBrittleSupport(columns, donor);
        const double felsicFactor = 0.5 * gravity * felsicBuoyancyDensity;
        const double donorFelsicPotential = felsicFactor * donorFelsic * donorFelsic;
        const double excessPotential = donorFelsicPotential - donorSupport.integratedSupportForceNewtonsPerMeter;
        if (!(excessPotential > 0.0)) {
            continue;
        }
        const double supportedThicknessMeters =
            felsicFactor > 0.0 ? std::sqrt(donorSupport.integratedSupportForceNewtonsPerMeter / felsicFactor) : 0.0;
        const double excessOrogenThickness = std::max(0.0, donorFelsic - supportedThicknessMeters);
        const double ductileChannelThickness = std::max(0.0, donorFelsic - donorSupport.brittleCrustThicknessMeters);
        if (!(excessOrogenThickness > 100.0) || !(ductileChannelThickness > 100.0)) {
            continue;
        }
        const double continentalConfinement =
            receiverFelsic / (receiverFelsic + lowerCrustContinentalConfinementScaleMeters);
        const double donorThermalLid = std::max(
            columns.lithosphereThicknessMeters[donor] + 0.40 * columns.cratonicKeelThicknessMeters[donor], 1000.0);
        const double mohoFraction = std::clamp(donorFelsic / donorThermalLid, 0.0, 1.0);
        const double surfaceTemperature = columns.surfaceTemperatureKelvin[donor];
        const double conductiveMohoTemperature =
            surfaceTemperature +
            mohoFraction * std::max(0.0, columns.mantleTemperatureKelvin[donor] - surfaceTemperature);
        const double radiogenicSelfHeatingKelvin =
            (bulkContinentalRadiogenicHeatProductionWattsPerCubicMeter * donorFelsic * donorFelsic) /
            (2.0 * continentalCrustThermalConductivityWattsPerMeterKelvin);
        const double mohoTemperature =
            std::min(columns.mantleTemperatureKelvin[donor], conductiveMohoTemperature + radiogenicSelfHeatingKelvin);
        const double lowerCrustViscosity = computeLowerCrustFelsicViscosityPascalSeconds(mohoTemperature);
        // McKenzie et al. (2000) / Bird (1991) Arrhenian exponential-viscosity Poiseuille channel diffusivity:
        // D = 2 * Delta_rho_eff * g * h_e^3 / eta_lc(T_Moho), bounded above by the uniform-viscosity channel H^3 / 12.
        const double thermalGradientKelvinPerMeter =
            std::max((mohoTemperature - surfaceTemperature) / std::max(donorFelsic, 1000.0), 1.0e-3);
        const double rawEFoldingThicknessMeters =
            (material::universalGasConstantJoulesPerMoleKelvin * mohoTemperature * mohoTemperature) /
            (lowerCrustActivationEnergyJoulesPerMole * thermalGradientKelvinPerMeter);
        const double eFoldingThicknessMeters =
            std::clamp(rawEFoldingThicknessMeters, 500.0, 0.5 * ductileChannelThickness);
        const double exponentialChannelCubed =
            2.0 * eFoldingThicknessMeters * eFoldingThicknessMeters * eFoldingThicknessMeters;
        const double uniformChannelCubed =
            (ductileChannelThickness * ductileChannelThickness * ductileChannelThickness) / 12.0;
        const double diffusivity =
            continentalConfinement *
            (felsicBuoyancyDensity * gravity * std::min(exponentialChannelCubed, uniformChannelCubed)) /
            lowerCrustViscosity;
        const double drivingThicknessDrop = std::min(std::abs(felsicDifference), excessOrogenThickness);
        const double rawSpreadMass = diffusivity * (drivingThicknessDrop / std::max(edge.centerDistanceMeters, 1.0)) *
                                     edge.edgeLengthMeters * substepDuration * felsicDensity;
        edgeRawSpreadMass[edgeIndex] = rawSpreadMass;
        cellOutgoingSpreadMass[donor] += rawSpreadMass;
        cellIncomingSpreadMass[receiver] += rawSpreadMass;
    }

    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        if (!(edgeRawSpreadMass[edgeIndex] > 0.0)) {
            continue;
        }
        const auto& edge = grid.edges[edgeIndex];
        const std::uint32_t first = edge.firstCellIndex;
        const std::uint32_t second = edge.secondCellIndex;
        const bool firstIsDonor = columns.felsicThicknessMeters[first] > columns.felsicThicknessMeters[second];
        const std::uint32_t donor = firstIsDonor ? first : second;
        const std::uint32_t receiver = firstIsDonor ? second : first;

        const double donorArea = std::max(grid.cellAreasSquareMeters[donor], 1.0);
        const auto donorSupport = planetColumns::computeContinentalBrittleSupport(columns, donor);
        const double felsicFactor = 0.5 * gravity * felsicBuoyancyDensity;
        const double supportedThicknessMeters =
            felsicFactor > 0.0 ? std::sqrt(donorSupport.integratedSupportForceNewtonsPerMeter / felsicFactor) : 0.0;
        const double excessDonorMass =
            std::max(0.0, columns.felsicThicknessMeters[donor] - supportedThicknessMeters) * felsicDensity * donorArea;
        const double maxDonorFelsic = std::min(0.25 * columns.felsicMassKilograms[donor], 0.50 * excessDonorMass);
        const double donorLimiter =
            cellOutgoingSpreadMass[donor] > maxDonorFelsic ? (maxDonorFelsic / cellOutgoingSpreadMass[donor]) : 1.0;
        const double maxReceiverMantle = 0.15 * columns.mantleMassKilograms[receiver];
        const double receiverLimiter = cellIncomingSpreadMass[receiver] > maxReceiverMantle
                                           ? (maxReceiverMantle / cellIncomingSpreadMass[receiver])
                                           : 1.0;
        const double spreadMass = edgeRawSpreadMass[edgeIndex] * std::min(donorLimiter, receiverLimiter);
        if (!(spreadMass > 0.0)) {
            continue;
        }
        const double donorCrustMass =
            std::max(columns.basaltMassKilograms[donor] + columns.felsicMassKilograms[donor], 1.0);
        const double spreadCrustEnergy = spreadMass * (columns.crustInternalEnergyJoules[donor] / donorCrustMass);
        const double receiverMantleMass = std::max(columns.mantleMassKilograms[receiver], 1.0);
        const double spreadMantleEnergy =
            spreadMass * (columns.mantleInternalEnergyJoules[receiver] / receiverMantleMass);

        felsicDelta[donor] -= spreadMass;
        felsicDelta[receiver] += spreadMass;
        mantleDelta[receiver] -= spreadMass;
        mantleDelta[donor] += spreadMass;
        crustEnergyDelta[donor] -= spreadCrustEnergy;
        crustEnergyDelta[receiver] += spreadCrustEnergy;
        mantleEnergyDelta[receiver] -= spreadMantleEnergy;
        mantleEnergyDelta[donor] += spreadMantleEnergy;
    }
}

} // namespace derivean::simulation::columnTectonics
