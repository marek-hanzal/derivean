#pragma once

namespace derivean::carbon {

inline constexpr double CarbonDioxideMolarKg = 0.04401;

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

} // namespace derivean::carbon
