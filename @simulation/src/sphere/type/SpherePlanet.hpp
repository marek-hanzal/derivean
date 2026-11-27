#pragma once

#include "geometry/type/Vec3.hpp"
#include "planet/type/Planet.hpp"
#include "sphere/type/IcoGrid.hpp"
#include "sphere/type/SphereMantle.hpp"

#include <cstdint>
#include <memory>
#include <vector>

namespace derivean::sim {

// Closed mass and energy ledger for the self-consistent sphere planet (m³ of solid rock & water).
struct SphereLedger {
    double initialFelsic{};     // m³ total finite felsic inventory (crust + sediment + interior)
    double initialBasalt{};     // m³ total finite basalt inventory (crust + interior)
    double interiorFelsic{};    // m³ undifferentiated felsic potential remaining in mantle
    double interiorBasalt{};    // m³ mafic mantle reservoir
    double waterInventory{};    // m³ finite global H2O inventory
    double differentiated{};    // m³ felsic extracted via hydrated subduction
    double subducted{};         // m³ basalt recycled back into mantle
    double erupted{};           // m³ basalt emplaced at ridges & hotspots
    double eroded{};            // m³ rock weathered into sediment
    double deposited{};         // m³ sediment transported & deposited
};

// Lagrangian continental crust parcel (Marker-in-Cell) drifting on S² with zero Eulerian numerical diffusion.
struct CrustParcel {
    Vec3 dir;         // unit ECEF position on S²
    double volume{};  // m³ conserved felsic rock volume
    int32_t hint{-1}; // cached nearest IcoGrid cell for O(1) triangle lookup
};

// Self-consistent sphere-first planet state on an icosahedral dual Voronoi mesh (zero Voronoi plates!).
// Plates, continents, oceans, trenches, ridges and orogens emerge purely from mantle convection,
// planetary rotation Ω(t), viscoplastic yield-stress lithosphere (van Heck & Tackley 2008), and
// finite mass/energy conservation — running continuously from Hadean magma ocean into player time.
struct SpherePlanet {
    uint64_t seed{};
    double time{};                 // yr since planet formation (0 = molten Hadean)
    double pendingYears{};         // yr accumulated during real-time play toward next geological update
    double seaLevel{};             // m above PlanetRadius
    double surfaceWater{};         // m³ condensed liquid ocean
    double surfaceKelvin{1800.0};  // K mean radiating surface temperature
    double salinity{};             // kg/m³ ocean salinity
    std::shared_ptr<const IcoGrid> grid;
    SphereMantle mantle;
    SphereLedger ledger;

    // Conservative finite-volume crust reservoirs per Voronoi cell (m³) + Lagrangian felsic parcels.
    std::vector<CrustParcel> parcels; // Marker-in-Cell felsic parcels (sum of volumes == sum of felsic)
    std::vector<double> felsic;       // m³ buoyant continental crust (projected from parcels)
    std::vector<double> basalt;       // m³ dense mafic oceanic crust
    std::vector<double> sediment;     // m³ weathered & transported cover

    // Continuous physical state fields per cell.
    std::vector<float> crustAge;      // yr since ridge/magma resurfacing
    std::vector<float> meltTime;      // yr of last magmatic event
    std::vector<float> magmaShare;    // 0..1 surface molten fraction (1.0 in Hadean magma ocean)
    std::vector<float> viscosity;     // dimensionless effective viscoplastic viscosity η_eff
    std::vector<Vec3> velocity;       // m/yr emergent plate velocity in ECEF ℝ³
    std::vector<float> divergence;    // 1/yr emergent surface divergence (>0 ridge, <0 subduction)
    std::vector<float> strainRate;    // 1/yr second strain-rate invariant ε̇_II
    std::vector<float> mantleTemp;    // K cached mantle thermal anomaly per cell
    std::vector<Basement> basement;

    // Derived surface, climate and thermal fields per cell.
    std::vector<float> elevation;     // m above PlanetRadius
    std::vector<float> crust;         // m total crust thickness (felsic + basalt + sediment) / area
    std::vector<float> temperature;   // K annual mean surface temperature
    std::vector<float> precipitation; // m/yr baseline precipitation
    std::vector<float> geotherm;      // K/m crustal geothermal gradient
    std::vector<float> digFloor;      // m below surface (physical brittle-ductile limit)
};

} // namespace derivean::sim
