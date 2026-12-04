#pragma once

namespace derivean::carbon {

struct CarbonSolution {
    double atmosphereMol{};
    double dissolvedMol{}; // CO2(aq), bicarbonate and carbonate together
    double pH{};           // zero when there is no liquid solvent
    double calciteSaturation{};
    double aqueousCo2Mol{}; // neutral CO₂(aq) and hydrated carbonic acid
};

struct OceanCarbonEquilibrium {
    double solutionKg{};
    double gasBackgroundWeightPa{};
    double gasBackgroundMolarWeightPa{};
    double henryColumn{};
    double firstDissociation{};
    double secondDissociation{};
    double waterIonization{};
    double calciteSolubility{};
};

// Liquid solvent only. Salinity uses the ocean's salt mass per cubic metre.
OceanCarbonEquilibrium oceanCarbonEquilibrium(double waterKg, double kelvin, double salinityKgM3,
                                             double oxygenWeightPa, double vaporKgM2);

// Carbon and calcium are amounts of substance. Alkalinity is signed equivalents.
CarbonSolution equilibrateOceanCarbon(const OceanCarbonEquilibrium& ocean, double carbonMol,
                                      double alkalinityEq, double calciumMol);
CarbonSolution equilibrateOceanCarbon(double carbonMol, double alkalinityEq, double calciumMol,
                                      double waterKg, double kelvin, double salinityKgM3,
                                      double oxygenWeightPa, double vaporKgM2);
// Closed-ocean carbonate speciation at fixed dissolved inorganic carbon (DIC), alkalinity, and Ca²⁺:
// solves exact charge balance for pH, calcite saturation, and CO2(aq) without re-equilibrating air.
CarbonSolution speciateOceanCarbon(const OceanCarbonEquilibrium& ocean, double dissolvedMol,
                                   double alkalinityEq, double calciumMol,
                                   double atmosphereMol = 0.0);

} // namespace derivean::carbon
