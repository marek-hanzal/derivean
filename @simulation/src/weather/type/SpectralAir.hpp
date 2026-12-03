#pragma once

#include "geometry/type/Vec3.hpp"
#include "radiation/type/AirColumnGas.hpp"
#include "spectral/type/SpectralBasis.hpp"
#include "volcanism/type/VolcanicAir.hpp"
#include "weather/type/StormCell.hpp"

#include <cstdint>
#include <vector>

namespace derivean::weather {

// Point sample of the global atmosphere at any 3D point (unitDir, altitude) in ECEF ℝ³.
struct AirSample {
    geometry::Vec3 wind;               // m/s tangent vector in ECEF ℝ³
    double temperature{};              // K
    double pressure{};                 // Pa (local station pressure at altitude)
    double seaLevelPressure{101325.0}; // Pa (MSL synoptic pressure, DREV-020)
    double densityKgM3{1.225};         // kg/m³, mixture air density from AirThermodynamics
    double heatCapacityJkgK{1004.0};   // J/(kg K), NASA Glenn mixture C_p(T)
    double humidity{};                 // 0..1 relative humidity
    double precipitation{};            // m/s (rain + snow water equivalent)
    double snowShare{};                // 0..1
    double cloudCover{};               // 0..1
    double dust{};                     // kg/m³, dust / aerosol load
    double volcanicAshOpticalDepth{};
    double snowpack{};                 // kg/m² (= mm SWE) authoritative surface snowpack (DREV-014)
    double soilMoisture{};             // kg/m² authoritative soil moisture reservoir (DREV-014)
    double surfaceWater{};             // kg/m² authoritative land surface water reservoir (DREV-014)
};

// Closed water inventory in kg, including the primordial stock still unavailable to the weather.
struct WaterCycleLedger {
    double initialMassKg{};
    double interiorMassKg{};    // geologic water bound in melt or cumulates
    double uncondensedMassKg{}; // background steam available to surface condensation
    double oceanMassKg{};
    double lakeMassKg{};        // inland standing water after local weather transfers
    double riverMassKg{};       // running channel water held outside the standing reservoirs
    double vapourMassKg{};
    double snowpackMassKg{};
    double surfaceMassKg{};
    double soilMassKg{};
    double escapedMassKg{};     // water irreversibly lost to space via atmospheric H escape
    double totalMassKg() const { return interiorMassKg + uncondensedMassKg + oceanMassKg + lakeMassKg + riverMassKg + vapourMassKg + snowpackMassKg + surfaceMassKg + soilMassKg + escapedMassKg; }
};

// Pure spectral Y_lm + FFT global atmosphere state (no cubed-sphere stencils, no CG, no seams).
struct SpectralAir {
    spectral::SpectralBasis basis;
    double rotation{};                    // rad/s planetary spin Ω
    double timeSeconds{};                 // calendar seconds elapsed
    double referencePressurePa{101325.0}; // planetary mean before synoptic perturbations
    radiation::AirColumnGas gas;
    double tropopauseKelvin{185.0};

    // Spectral vorticity ζ_lm (real and imaginary parts, size == basis.modes).
    std::vector<double> zetaRe, zetaIm;
    // Grid-space fields (size == nLat * nLon, j=0 northmost .. nLat-1 southmost, i=0 lon=0 .. 2π).
    std::vector<double> orography;      // m relative to the air model's vertical datum
    std::vector<double> landMask;       // 1 minus marine surface fraction, including inland lakes
    std::vector<double> magma;          // 0..1 surface magma ocean / rift fraction
    std::vector<double> seaSurfaceTemp; // K coupled ocean SST sampled from planet::Planet (drives air-sea heat exchange)
    std::vector<double> seaIce;         // 0..1 coupled sea-ice concentration (albedo & evaporation lid)
    std::vector<double> vorticity;      // 1/s
    std::vector<double> stream;         // m²/s
    std::vector<double> eastWind;       // m/s
    std::vector<double> northWind;      // m/s
    std::vector<double> temperature;    // K, surface air
    std::vector<double> moisture;       // kg/m², column water vapour
    std::vector<double> snowpack;       // kg/m², snow water equivalent on land
    std::vector<double> soilMoisture;   // kg/m², soil water store on land
    std::vector<double> surfaceWater;   // kg/m², overland/freshwater runoff store on land
    std::vector<double> pressure;       // Pa, sea-level / surface pressure
    std::vector<double> precipitation;  // m/s (single authoritative flux incl. storm condensation)
    std::vector<double> cloudCover;     // 0..1
    std::vector<double> dust;           // kg/m³
    volcanism::VolcanicAir volcanic;
    std::vector<double> lakeCover;      // inland standing water share of each cell
    std::vector<double> lakeWaterKg;    // water in the cell's standing lakes, including weather transfers
    std::vector<double> lakeTargetKg;   // portion of the geological lake target credited from the liquid reserve
    WaterCycleLedger waterLedger;
    double condensedReferenceKg{};      // last geological condensation target, before weather transfers

    // Living Lagrangian mesoscale/synoptic storm vortices (hurricanes, comma cyclones, supercells).
    std::vector<StormCell> storms;
    uint64_t stormRng{};
};

} // namespace derivean::weather
