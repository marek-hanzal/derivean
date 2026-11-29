#pragma once

#include "astronomy/fn/Tide.hpp"
#include "geometry/type/Vec3.hpp"
#include "planet/type/Planet.hpp"
#include "sphere/type/IcoGrid.hpp"
#include "sphere/type/Impacts.hpp"
#include "sphere/type/SphereMantle.hpp"
#include "sphere/type/SphereTectonics.hpp"
#include "sphere/type/VolcanicTerrain.hpp"

#include <cstdint>
#include <memory>
#include <vector>

namespace derivean::sim {

inline constexpr double DryWaterLevel = -1e5;
struct VolcanicDepositSnapshot;

// Solid ledgers use m³ of original rock per lithology. The water ledger uses m³ of liquid equivalent.
struct SphereLedger {
    double initialFelsic{};     // m³ total finite felsic inventory (crust + sediment + interior)
    double initialBasalt{};     // m³ total finite basalt inventory (crust + interior)
    double interiorFelsic{};    // m³ undifferentiated felsic potential remaining in mantle
    double interiorBasalt{};    // m³ mafic mantle reservoir
    double waterInventory{};    // m³ finite global H2O inventory
    double differentiated{};    // m³ felsic extracted via hydrated subduction
    double erupted{};           // m³ basalt emplaced at ridges & hotspots
    double eroded{};            // m³ rock weathered into sediment
    double deposited{};         // m³ sediment transported & deposited
};

// Coupled physical and biogeochemical planetary state integrated forward from t = 0 RNG initial conditions
// (Walker et al. 1981; Zahnle et al. 2007; Korenaga 2013; Catling & Zahnle 2020) without hardcoded epoch dates.
struct PlanetaryState {
    double co2Bar{0.0004};       // bar atmospheric CO2 partial pressure
    double oxygenBar{0.21};      // bar atmospheric O2 partial pressure
    double reducedSink{0.0};     // Earth-equivalent crustal/mantle Fe2+ + volcanic reductant buffer
    double lithosphereM{85000.0};// m conductive rigid lithospheric lid thickness
    double felsicMaturity{1.0};  // 0..1 cumulative hydrated subduction felsic differentiation progress
    double sedimentMaturity{1.0};// 0..1 cumulative subaerial weathering & sedimentary cover progress
    double carbonateShare{1.0};  // 0..1 accumulated marine carbonate platform & limestone maturity
    double marineBio{1.0};       // 0..1 marine photosynthetic productivity
    double landFlora{1.0};       // 0..1 terrestrial plant & humic soil cover (requires O2 ozone shield + continents)
    double pelagicChalk{1.0};    // 0..1 pelagic coccolithophore chalk ooze maturity
};

// Self-consistent sphere-first planet state on an icosahedral dual Voronoi mesh (zero Voronoi plates).
// Plates, continents, oceans, trenches, ridges and orogens emerge from spherical mantle convection,
// planetary rotation Ω(t), Lagrangian rigid SO(3) brittle plates and finite mass/energy conservation,
// running continuously from Hadean magma ocean into player time.
struct SpherePlanet {
    uint64_t seed{};
    double time{};                 // yr since planet formation (0 = molten Hadean)
    double pendingYears{};         // yr accumulated during real-time play toward next geological update
    double seaLevel{};             // m above PlanetRadius
    double surfaceWater{};         // m³ condensed liquid geometry inventory (marine and fresh)
    double freshwaterVolume{};     // m³ of that inventory reserved in standing freshwater
    double surfaceKelvin{1800.0};  // K mean radiating surface temperature
    double primitiveSilicaMassFraction{0.45}; // bulk silicate mantle seeded at planet formation
    double salinity{};             // kg/m³ ocean salinity
    std::shared_ptr<const IcoGrid> grid;
    SphereMantle mantle;
    SphereLedger ledger;
    PlanetaryState state;          // physically integrated thermal, tectonic-lid, redox & biosphere state
    SphereTectonics tectonics;     // value-semantic rigid-plate state (immutable snapshots never alias!)
    std::vector<VolcanicVent> volcanicVents;
    std::shared_ptr<const VolcanicDepositSnapshot> volcanicDeposits;
    std::vector<int16_t> volcanicVentByCell; // edifice lookup across the source cell and its neighbors

    // Conservative finite-volume crust reservoirs per Voronoi cell (m³).
    std::vector<double> felsic;    // m³ buoyant continental crust (0 everywhere at t = 0)
    std::vector<double> basalt;    // m³ dense mafic oceanic crust
    std::vector<double> sediment;  // m³ of felsic source rock now in transported cover
    std::vector<double> basaltSediment; // m³ of basaltic source rock now in transported cover
    // Last rasterized tectonic baseline per cell (m³) so subsequent tectonic remappings apply incremental
    // deltas and preserve accumulated fluvial erosion & deposited sediment (DREV-035).
    std::vector<double> tectonicFelsic;
    std::vector<double> tectonicBasalt;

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
    std::vector<uint8_t> oceanWet;    // 1 = strictly flooded connected ocean cell (no shoreline dilation; DREV-015/041)
    std::vector<float> oceanMask;     // 1.0 = hydrologically ocean-connected (or 1-ring shoreline), 0.0 = landlocked interior
    std::vector<double> marinePoolLevel; // retained overflow below its sill, excluded from oceanWet
    WetTideMoments tideMoments;       // exact degree-1/2/3 moments of `oceanWet` for O(1) volume-conserving tide mean
    std::vector<Vec3> macroGrad;      // m/m smooth per-vertex tangent-plane elevation gradient (zero triangle seams)
    std::vector<float> crust;         // m total crust thickness (felsic + basalt + sediment) / area
    std::vector<float> temperature;   // K annual mean surface temperature
    std::vector<float> precipitation; // m/yr baseline precipitation
    std::vector<float> geotherm;      // K/m crustal geothermal gradient
    std::vector<float> digFloor;      // m below surface (physical brittle-ductile limit)
    std::vector<float> riverDischarge;// m³/yr persisted Priority-Flood river discharge (DREV-014)
    std::vector<float> freshwaterLevel;// m above PlanetRadius, standing freshwater only
    std::vector<float> riverLevel;    // m above PlanetRadius, channel stage only

    // Coupled ocean circulation fields per Voronoi cell (Stommel gyres, Ekman upwelling, thermohaline SST/salinity).
    std::vector<Vec3> oceanCurrent;   // m/s surface ocean velocity in ECEF ℝ³ (zero on dry land)
    std::vector<float> seaSurfaceTemp;// K coupled sea surface temperature
    std::vector<float> oceanSalinity; // kg/m³ surface salinity
    std::vector<float> oceanUpwelling;// m/s Ekman vertical upwelling (>0 cold deep water rising)
    std::vector<float> seaIce;        // 0..1 polar sea-ice concentration on wet ocean cells (Millero 1978)

    // Static per-cell cached factors (derived purely from seed/grid/mantle basis; immutable after init).
    std::vector<double> cratonBasinFactor; // m per unit contInterior for intracratonic rift/basin depression
    std::vector<uint32_t> mantleCellBin;   // IcoGrid cell -> mantle spectral grid bin index

    // Preserved geological impact craters & multi-ring basins accumulated across deep time (Holsapple 1993; Neukum & Ivanov 1994).
    std::vector<ImpactCrater> craters;
};

} // namespace derivean::sim
