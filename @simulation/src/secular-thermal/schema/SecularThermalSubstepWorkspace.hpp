#pragma once

#include "crust-evolution/schema/CrustPlanetState.hpp"
#include "crust-evolution/schema/CrustSubcycleWorkspace.hpp"
#include "planetary-isostasy/schema/PlanetaryIsostasyPlanetState.hpp"
#include "secular-thermal/schema/ImplicitSurfaceSkinSolution.hpp"
#include "secular-thermal/schema/MantleConvectionWorkspace.hpp"
#include "secular-thermal/schema/SecularThermalCellState.hpp"
#include "tectonic-plates/schema/PlateEdgeCrustForcing.hpp"
#include "tectonic-plates/schema/TectonicPlatePlanetState.hpp"

#include <cstddef>
#include <vector>

namespace derivean::simulation::secularThermal {

// Reusable per-run scratch buffers owned by the secular integrator across canonical substeps, including
// full candidate cell, tectonic, and crust buffers so every substep validates atomically before mutating state.
struct SecularThermalSubstepWorkspace {
    std::vector<double> upperMantleColumnMasses;
    std::vector<double> upperMantleRadiogenicMasses;
    std::vector<double> lowerMantleRadiogenicMasses;
    std::vector<double> upperMantleEnthalpies;
    std::vector<double> deferredUpperHeatJoulesPerSquareMeter;
    std::vector<double> lowerMantleEnthalpies;
    std::vector<double> upperMantleTemperatures;
    std::vector<double> lowerMantleTemperatures;
    std::vector<double> lowerMeltFractions;
    std::vector<double> preCoreLowerTemperatures;
    std::vector<double> coreFluxes;
    std::vector<double> absorbedSolarFluxes;
    std::vector<double> cellRadiogenicEnergiesPerSquareMeter;
    std::vector<double> cellCrustRadiogenicFluxesWattsPerSquareMeter;
    std::vector<double> startConvectionPotentials;
    std::vector<double> startDynamicViscosities;
    std::vector<ImplicitSurfaceSkinSolution> skinSolutions;
    std::vector<SecularThermalCellState> candidateCells;
    std::vector<tectonicPlates::PlateEdgeCrustForcing> edgeCrustForcings;
    std::vector<double> cellCrustGravitationalPotentials;
    tectonicPlates::TectonicPlatePlanetState candidateTectonicPlates{};
    crustEvolution::CrustPlanetState candidateCrust{};
    planetaryIsostasy::PlanetaryIsostasyPlanetState candidateIsostasy{};
    crustEvolution::CrustSubcycleWorkspace crustSubcycleWorkspace{};
    MantleConvectionWorkspace convectionWorkspace{};

    explicit SecularThermalSubstepWorkspace(std::size_t cellCount)
        : upperMantleColumnMasses(cellCount, 0.0), upperMantleRadiogenicMasses(cellCount, 0.0),
          lowerMantleRadiogenicMasses(cellCount, 0.0), upperMantleEnthalpies(cellCount, 0.0),
          deferredUpperHeatJoulesPerSquareMeter(cellCount, 0.0), lowerMantleEnthalpies(cellCount, 0.0),
          upperMantleTemperatures(cellCount, 0.0), lowerMantleTemperatures(cellCount, 0.0),
          lowerMeltFractions(cellCount, 0.0), preCoreLowerTemperatures(cellCount, 0.0), coreFluxes(cellCount, 0.0),
          absorbedSolarFluxes(cellCount, 0.0), cellRadiogenicEnergiesPerSquareMeter(cellCount, 0.0),
          cellCrustRadiogenicFluxesWattsPerSquareMeter(cellCount, 0.0), startConvectionPotentials(cellCount, 0.0),
          startDynamicViscosities(cellCount, 0.0), skinSolutions(cellCount), candidateCells(cellCount) {
    }
};

} // namespace derivean::simulation::secularThermal
