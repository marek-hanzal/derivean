#pragma once

#include "carbon/type/CarbonContext.hpp"
#include "tectonics/type/SurfaceExchange.hpp"
#include "petrology/constant/Crust.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::core { class Workers; }

namespace derivean::carbon {

inline constexpr double CalciumOxideMolarMass = 0.056077; // kg/mol
// CaO mass fractions from Gale et al. (2013) and Rudnick & Gao (2003), credits/planet.md.
inline constexpr double MaficCaMolM3 = 0.1139 * petrology::BasaltDensity / CalciumOxideMolarMass;
inline constexpr double FelsicCaMolM3 = 0.0359 * petrology::FelsicDensity / CalciumOxideMolarMass;
// Upper extrusive permeable basalt hydrothermal reaction zone (~600 m; Alt & Teagle 1999;
// Coogan & Gillis 2013; Krissansen-Totton et al. 2018, Table S1), carbonation efficiency
// (~80%; Foley 2015, Eq. 11), and normal oceanic basalt thickness (7.1 km; White et al. 1992).
inline constexpr double SeafloorReactionDepthM = 600.0;
inline constexpr double SeafloorAlterationEfficiency = 0.80;
inline constexpr double ReferenceOceanicCrustM = 7100.0;

struct LandCellWeathering {
    double areaSolid{};
    double supplyRate{};
    double kineticBase{};
};

struct MarineCellWeathering {
    int32_t cell{};          // TectonicGrid cell index
    double capacityMol{};    // exposed upper ~600 m reactive basalt Ca capacity (mol)
    double initialStockMol{};// cell reactive Ca stock at step start (mol, clamped to capacityMol)
    double kineticBase{};    // area * solidShare * reachShare * Arrhenius(poreKelvin)
    double supplyMolYr{};    // spatial ridge/magmatic reactive Ca supply allocated to this cell (mol/yr)
    double poreKelvin{};     // local bottom-water + hydrothermal pore temperature (K)
};

// Precomputed step-invariant surface weathering geometry/kinetics hoisted outside
// carbon substep loops so multi-substep solves avoid redundant full-grid scans.
struct CarbonWeatheringCache {
    bool valid{false};
    int32_t gridCells{};
    double landShare{};
    double marineBaseTotal{};
    double marineReactiveCapacityMol{};    // exposed upper ~600 m submarine basalt reactive Ca capacity (mol)
    double marineRidgeSupplyMolYr{};       // fresh submarine basalt reactive Ca emplacement rate from ridges (mol/yr)
    double initialReactiveSeafloorCaMol{}; // accessible reactive seafloor Ca stock snapshot at prepare time (mol)
    std::vector<LandCellWeathering> landCells;
    std::vector<MarineCellWeathering> marineCells;
};

struct CarbonWeatheringStep {
    double landMol{};
    double marineMol{};
    double marineReplenishedMol{};
    double nextReactiveSeafloorCaMol{};
};

CarbonWeatheringCache prepareCarbonWeathering(const CarbonView& view, core::Workers* workers = nullptr,
                                              std::span<const tectonics::SurfaceExchange> stepExchange = {},
                                              double exchangeDtYears = 0.0,
                                              std::span<const float> iceThicknessM = {},
                                              double landKineticBoost = 1.0);
// Pure read-only spatial weathering evaluation when `nextMarineStocks == nullptr`; writes updated
// per-cell stocks into `*nextMarineStocks` only when committing an accepted substep.
CarbonWeatheringStep stepCarbonWeatheringSpatial(const CarbonWeatheringCache& cache,
                                                 std::span<const double> marineStocks,
                                                 double carbonPa, double oceanPH,
                                                 double dtYears, double tempDriftK = 0.0,
                                                 std::vector<double>* nextMarineStocks = nullptr,
                                                 core::Workers* workers = nullptr);
// Commits accepted substep marine weathering onto `marineStocks`, clamping to silicate reserve.
double commitMarineWeatheringStep(const CarbonWeatheringCache& cache, std::vector<double>& marineStocks,
                                  double carbonPa, double oceanPH, double dtYears, double tempDriftK,
                                  double weatheredMol, double cationsMol, double silicateCalciumMol,
                                  core::Workers* workers = nullptr);
CarbonWeatheringStep stepCarbonWeathering(const CarbonWeatheringCache& cache, double reactiveSeafloorCaMol,
                                          double carbonPa, double oceanPH,
                                          double dtYears, double tempDriftK = 0.0);
double weatherableCationsMol(const CarbonWeatheringCache& cache, double carbonPa, double oceanPH,
                             double dtYears, double tempDriftK = 0.0);

// Potential moles of divalent cations released from the committed surface
// during this interval. The carbon cycle debits the finite mineral inventory.
double weatherableCationsMol(const CarbonView& view, double carbonPa, double oceanPH,
                             double dtYears, core::Workers* workers = nullptr);

} // namespace derivean::carbon
