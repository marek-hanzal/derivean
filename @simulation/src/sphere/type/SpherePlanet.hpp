#pragma once

#include "astronomy/fn/Tide.hpp"
#include "geometry/type/Vec3.hpp"
#include "petrology/type/Basement.hpp"
#include "sphere/type/EventLedger.hpp"
#include "grid/type/IcoGrid.hpp"
#include "sphere/type/Impacts.hpp"
#include "mantle/type/MantleSample.hpp"
#include "mantle/type/MantleState.hpp"
#include "sphere/type/SphereRiverExchange.hpp"
#include "sphere/type/SphereTectonics.hpp"
#include "sphere/type/VolcanicTerrain.hpp"

#include <cstdint>
#include <memory>
#include <vector>

namespace derivean::sim {

// Single authoritative tectonic & geological simulation level: L5 = 10,242 Voronoi cells
// (~223 km mean spacing, matching the physical validity regime h >= H_lith of 2D thin-sheet
// lithospheric mechanics; England & McKenzie 1982; Bird 1998, docs/credits/planet.md).
// Finer surface relief, river channels, globe display meshes, and local voxel horizons project
// directly from this single authoritative planetary truth.
inline constexpr int AuthoritativeGlobeLevel = 5;
inline constexpr double DryWaterLevel = -1e5;
struct VolcanicDepositSnapshot;
struct SphereLandform;
struct SphereRiverWater;

// Solid ledgers use m³ of original rock per lithology. The water ledger uses m³ of liquid equivalent.
struct SphereLedger {
    double initialFelsic{};     // m³ initial felsic crust inventory (0 at post-Theia Year Zero; fixtures may seed synthetic caps)
    double initialBasalt{};     // m³ total finite basalt inventory (crust + interior)
    double interiorFelsic{};    // m³ recycled felsic returned to the mantle by subduction, delamination, or remelting
    double interiorBasalt{};    // m³ mafic mantle reservoir
    double waterInventory{};    // m³ liquid equivalent, all H₂O in the planet
    double dissolvedWater{};    // m³ liquid equivalent, dissolved in mantle melt
    double trappedWater{};      // m³ liquid equivalent, retained in mantle cumulates
    double boundWater{};        // m³ liquid equivalent, bound in altered crust
    double slabWater{};         // m³ liquid equivalent in sinking crust above the mantle reservoir
    double magmaticWater{};     // m³ liquid equivalent dissolved in crustal magma
    double iceSheetWater{};     // m³ liquid equivalent locked in continental ice sheets / glaciers
    double escapedWater{};      // m³ liquid equivalent irreversibly lost to space via moist/runaway H escape
    double oceanSaltKg{};       // kg conserved dissolved marine salt inventory (salinity = oceanSaltKg / marineVolume)
    double felsicFromBasalt{};   // m³ felsic extracted from a mass-equivalent portion of the mafic inventory
    double differentiated{};    // m³ cumulative felsic extraction from both sources
    double erupted{};           // m³ basalt emplaced at ridges & hotspots
    double eroded{};            // m³ rock weathered into sediment
    double deposited{};         // m³ sediment transported & deposited
    double liveVolcanicFelsic{}; // m³ felsic rock debited into live volcanic deposits and airborne ash
    double liveVolcanicBasalt{}; // m³ basalt rock debited into live volcanic deposits and airborne ash
};

struct SphereCarbon {
    double inventoryMol{};       // total modeled carbon, including atmospheric CO₂
    double mantleMol{};
    double dissolvedMol{};       // dissolved inorganic carbon in the ocean
    double carbonateMol{};       // reactive marine surface CaCO₃ (pelagic / upper-crustal pool)
    double buriedCarbonateMol{}; // buried continental/shelf limestone isolated from ocean dissolution
    double slabMol{};            // solid CaCO₃ in sinking crust
    double calciumInventoryMol{};
    double silicateCalciumMol{};    // reactive Ca bound in silicate rock
    double dissolvedCalciumMol{};   // weathered Ca, including the nonvolatile stock during dry intervals
    double reactiveSeafloorCaMol{}; // uncarbonated Ca in upper ~600 m submarine basalt (subset of silicateCalciumMol)
    double oceanPH{};               // zero without a liquid solvent
    double calciteSaturation{};
    double equilibratingMol{};   // part of mantleMol in melt connected to the atmosphere

    bool operator==(const SphereCarbon&) const = default;
};

struct MagmaticStock {
    double volume{};    // m³ of the stock's source rock equivalent still cooling
    double enthalpy{};  // J of sensible and latent heat not yet released
    double water{};     // m³ liquid equivalent carried by the melt
    double carbonMol{}; // mol dissolved CO₂ retained in the melt (Dixon et al. 1995; Dasgupta & Hirschmann 2010)
};

struct MagmaticCrust {
    MagmaticStock intrusion;
    MagmaticStock lava;
    MagmaticStock felsic;
};

struct VolcanicFeed {
    double extrusiveM3S{}; // basalt-equivalent m³/s of new magma supplied to surface in the committed step
    double arcM3S{};        // part of that volume rate supplied by hydrous wedge melting

    bool operator==(const VolcanicFeed&) const = default;
};

struct CrustAlteration {
    double shallowWater{}; // m³ liquid equivalent in basalt within reach of circulation
    double buriedWater{};  // m³ liquid equivalent below the zone of circulation
    double residue{};      // m³ basalt equivalent after felsic melt extraction
};

// Coupled physical and biogeochemical planetary state integrated forward from t = 0 RNG initial conditions
// (Walker et al. 1981; Zahnle et al. 2007; Korenaga 2013; Catling & Zahnle 2020) without hardcoded epoch dates.
struct PlanetaryState {
    double co2Bar{0.0004};       // bar of atmospheric CO2 column weight
    double oxygenBar{};          // bar of atmospheric O2 column weight
    double mantlePotentialKelvin{1600.0}; // K, mantle adiabat reduced to the surface pressure
    double coreKelvin{5250.0};            // K, core temperature at the core-mantle boundary (Nimmo 2015)
    double innerCoreRadiusM{};            // m, crystallized solid Fe-Ni inner core radius (Barnes et al. 2020)
    double magneticFieldMicroT{};         // µT, surface geodynamo dipole intensity (Christensen & Aubert 2006)
    double cmbHeatFlux{};                 // W/m², CMB heat flux into the mantle (per planet surface area)
    double equilibratingMeltKgM2{};      // kg/m² mantle melt in the last volatile partition
    bool magmaOceanClosed{};            // connected magma ocean has acquired a stiff boundary
    double heatPipeFlux{};               // W/m² released at the surface by cooling magmatic stocks
    double magmaExtractionFlux{};       // W/m² net mantle debit from melt transport and recycling
    double volcanicExtrusionKgM2s{};    // kg/(m² s) of new melt erupting at the surface
    double ridgeMagmaKm3Yr{};           // km³/yr passive spreading-ridge magma extraction
    double arcMagmaKm3Yr{};             // km³/yr hydrous subduction-arc magma extraction
    double plumeMagmaKm3Yr{};           // km³/yr active intraplate-plume magma extraction
    double mantleHeatFlux{0.05};          // W/m² total heat into the surface column
    double surfaceThermalResponse{}; // K surface response per K of local mantle contrast
    double surfacePressurePa{101325.0}; // Pa, dry gases and the uncondensed water column
    double boilingKelvin{373.0};          // K, liquid stability limit at surface pressure
    double bondAlbedo{0.30};             // planetary Bond albedo (0.10 magma ocean / 0.30 temperate Earth)
    double lithosphereM{85000.0};// m area-weighted conductive lid thickness
    double felsicMaturity{1.0};  // 0..1 cumulative felsic differentiation progress
    // Feedback from a future biosphere step. Abiotic evolution leaves these at zero.
    double marineBio{};          // 0..1 marine photosynthetic productivity
    double landFlora{};          // 0..1 terrestrial vegetation cover
    double pelagicChalk{};       // 0..1 biogenic carbonate production
};

struct CrustTransportGeometry;

// Material and mechanical state on the spherical finite-volume mesh. Each snapshot owns its fields.
struct SpherePlanet {
    uint64_t seed{};
    double time{};                 // yr since planet formation (0 = molten Hadean)
    double pendingYears{};         // yr accumulated during real-time play toward next geological update
    double nextStepYears{};        // cached interval for this committed state, zero before evaluation
    double seaLevel{};             // m above PlanetRadius
    int32_t marineSourceCell{-1};   // representative cell of the published reference ocean
    double surfaceWater{};         // m³ condensed liquid geometry inventory (marine and fresh)
    double weatherDatumM{};        // altitude that represents the global hydrostatic surface pressure
    double freshwaterVolume{};     // m³ of that inventory reserved in standing freshwater
    double surfaceKelvin{1800.0};  // K mean radiating surface temperature
    double primitiveSilicaMassFraction{0.45}; // bulk silicate mantle seeded at planet formation
    double salinity{};             // kg/m³ ocean salinity
    std::shared_ptr<const grid::IcoGrid> grid;
    std::shared_ptr<const CrustTransportGeometry> crustTransport; // immutable geometry shared across checkpoints
    mantle::MantleState mantle;
    SphereLedger ledger;
    SphereCarbon carbon;
    PlanetaryState state;          // physically integrated thermal, tectonic-lid, redox & biosphere state
    SphereTectonics tectonics;     // local lithospheric damage and deep slab reservoir
    std::vector<VolcanicVent> volcanicVents;
    std::shared_ptr<const VolcanicDepositSnapshot> volcanicDeposits;
    std::shared_ptr<const SphereLandform> landform;
    std::shared_ptr<const SphereRiverWater> riverWater;
    std::vector<SphereRiverExchange> landformExchange; // accepted fluvial exchange since the last refinement step

    // Conservative finite-volume crust reservoirs per Voronoi cell (m³).
    std::vector<double> felsic;    // m³ buoyant continental crust (0 everywhere at t = 0)
    std::vector<double> primordialMafic; // m³ basalt equivalent in the shallow primordial melt
    std::vector<double> basalt;    // m³ dense mafic oceanic crust
    std::vector<double> sediment;  // m³ of felsic source rock now in transported cover
    std::vector<double> basaltSediment; // m³ of basaltic source rock now in transported cover
    std::vector<MagmaticCrust> magmaticCrust; // mafic intrusions and lava, and felsic melt per cell
    std::vector<CrustAlteration> alteredCrust; // hydrated basalt and dense residue, allocated after wetting
    // Continuous physical state fields per cell.
    std::vector<float> solidLid;      // m local conductive lid thickness
    std::vector<float> cratonKeel;    // 0..1 advected depleted lithospheric keel / cratonization state (Jordan 1978)
    std::vector<float> crustAge;      // yr since ridge/magma resurfacing
    std::vector<float> meltTime;      // yr of last magmatic event
    std::vector<float> magmaShare;    // 0..1 surface molten fraction (1.0 in Hadean magma ocean)
    std::vector<float> viscosity;     // dimensionless effective viscoplastic viscosity η_eff
    std::vector<geometry::Vec3> velocity;       // m/yr emergent plate velocity in ECEF ℝ³
    std::vector<float> divergence;    // 1/yr emergent surface divergence (>0 ridge, <0 subduction)
    std::vector<float> shearRate;     // 1/yr deviatoric horizontal strain invariant
    std::vector<float> strainRate;    // 1/yr second strain-rate invariant ε̇_II
    std::vector<float> mantleTemp;    // K cached mantle thermal anomaly per cell
    std::vector<petrology::Basement> basement;

    // Local volumes carried across changes in basin geometry.
    std::vector<double> marineCellM3; // m³ of primary and detached marine liquid per Voronoi cell
    std::vector<double> freshwaterCellM3; // m³ of standing freshwater carried between geological steps

    // Derived surface, climate and thermal fields per cell.
    std::vector<float> elevation;     // m above PlanetRadius
    std::vector<uint8_t> oceanWet;    // 1 = strictly flooded connected ocean cell (no shoreline dilation; DREV-015/041)
    std::vector<float> oceanMask;     // 1.0 = hydrologically ocean-connected (or 1-ring shoreline), 0.0 = landlocked interior
    std::vector<double> marinePoolLevel; // retained overflow below its sill, excluded from oceanWet
    astronomy::WetTideMoments tideMoments;       // exact degree-1/2/3 moments of `oceanWet` for O(1) volume-conserving tide mean
    std::vector<float> curvature;    // m/m² local Laplacian of the published elevation
    std::vector<geometry::Vec3> macroGrad;      // m/m smooth per-vertex tangent-plane elevation gradient (zero triangle seams)
    std::vector<float> crust;         // m total crust thickness (felsic + basalt + sediment) / area
    std::vector<float> temperature;   // K annual mean surface temperature
    std::vector<float> precipitation; // m/yr baseline precipitation
    std::vector<float> geotherm;      // K/m crustal geothermal gradient
    std::vector<float> digFloor;      // m below surface (physical brittle-ductile limit)
    std::vector<float> riverDischarge;// m³/yr persisted Priority-Flood river discharge (DREV-014)
    std::vector<double> freshwaterLevel; // m above PlanetRadius, derived standing freshwater head
    std::vector<float> riverLevel;    // m above PlanetRadius, channel stage only

    // Coupled ocean circulation fields per Voronoi cell (Stommel gyres, Ekman upwelling, thermohaline SST/salinity).
    std::vector<geometry::Vec3> oceanCurrent;   // m/s surface ocean velocity in ECEF ℝ³ (zero on dry land)
    std::vector<float> seaSurfaceTemp;// K coupled sea surface temperature
    std::vector<float> oceanSalinity; // kg/m³ surface salinity
    std::vector<float> oceanUpwelling;// m/s Ekman vertical upwelling (>0 cold deep water rising)
    std::vector<float> seaIce;        // 0..1 polar sea-ice concentration on wet ocean cells (Millero 1978)

    // Static per-cell cached factors (derived purely from seed/grid/mantle basis; immutable after init).
    std::shared_ptr<const std::vector<grid::TriangleSample>> mantleSurfaceSamples; // crust interpolation at each mantle grid node
    std::shared_ptr<const std::vector<mantle::MantleInterpolation>> mantleCellSamples; // mantle stencil at each crust cell

    // Preserved geological impact craters & multi-ring basins accumulated across deep time (Holsapple 1993; Neukum & Ivanov 1994).
    std::shared_ptr<const std::vector<PrimordialImpactor>> impactors;
    std::vector<ImpactCrater> craters;
    std::vector<VolcanicFeed> volcanicFeed; // per-cell rates, empty when no fresh surface magma was supplied
    EventLedger eventLedger;                // authoritative record of major planetary shocks

    double peakLidSpeedMPerYear{};  // peak committed velocity on conductive solid lid cells
    double rmsLidSpeedMPerYear{};   // area-weighted RMS committed velocity on conductive solid lid cells
};

} // namespace derivean::sim
