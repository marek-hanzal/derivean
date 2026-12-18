#pragma once

#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "crustal-surface/schema/CrustalProvenanceState.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalSurface {

inline constexpr std::uint32_t crustalStratigraphyLayerCount = 4U;
inline constexpr std::uint32_t basementLayerIndex = 0U;
inline constexpr std::uint32_t lowerCrustLayerIndex = 1U;
inline constexpr std::uint32_t upperCrustLayerIndex = 2U;
inline constexpr std::uint32_t surfaceCapLayerIndex = 3U;

// Exact per-species thickness entry inside a multi-species stratigraphic layer cell.
struct StratigraphyLayerSpeciesEntry {
    std::uint8_t speciesKey = 0U;
    float thicknessMeters = 0.0F;

    bool operator==(const StratigraphyLayerSpeciesEntry&) const = default;
};

// Compact canonical sparse inventory for one stratigraphic layer storing all active species for cells
// carrying >= 2 species. Empty and single-species cells store zero entries here and are represented
// exactly by layerThicknessMeters + layerPrimarySpeciesKeys; layerPrimary/Secondary* are maintained
// as a synchronized cached top-2 summary for display consumers.
struct StratigraphyLayerMultiSpeciesInventory {
    // Strictly ascending unique cell indices carrying >= 2 active species.
    std::vector<std::uint32_t> cellIndices;
    // CSR offsets into speciesEntries (empty when cellIndices is empty, else cellIndices.size() + 1).
    std::vector<std::uint32_t> entryOffsets;
    // Per-cell species entries sorted strictly ascending by speciesKey within each cell slice.
    std::vector<StratigraphyLayerSpeciesEntry> speciesEntries;

    bool operator==(const StratigraphyLayerMultiSpeciesInventory&) const = default;
};

// Exact double-precision per-species thickness entry inside a persisted unfinished mobile surface-fluid cell.
struct PendingMobileSurfaceFluidSpeciesEntry {
    std::uint8_t speciesKey = 0U;
    double thicknessMeters = 0.0;

    bool operator==(const PendingMobileSurfaceFluidSpeciesEntry&) const = default;
};

// Persisted unfinished mobile surface-fluid state for one Voronoi cell whose component hit the per-step substep budget
// before solidifying or reaching hydrostatic equilibrium. Held outside solidified surfaceCap until finalized so
// continuation and save/load preserve exact total mass, species fractions, temperature, rheology, and remaining time.
struct PendingMobileSurfaceFluidCell {
    std::uint32_t cellIndex = 0U;
    double thicknessMeters = 0.0;
    double temperatureKelvin = 0.0;
    double sourceTemperatureKelvin = 0.0;
    double remainingSpreadDurationSeconds = 0.0;
    double solidusTemperatureKelvin = thermodynamics::basaltEquationOfState.solidus.referenceTemperatureKelvin;
    double liquidusTemperatureKelvin = thermodynamics::basaltEquationOfState.liquidus->referenceTemperatureKelvin;
    double lockupCrystalFraction = 0.55;
    double fluidDensityKilogramsPerCubicMeter =
        thermodynamics::basaltEquationOfState.referenceDensityKilogramsPerCubicMeter;
    double naturalLogLiquidViscosityPascalSeconds = 4.605170185988092;
    double specificHeatCapacityJoulesPerKilogramKelvin =
        thermodynamics::basaltEquationOfState.specificHeatCapacityJoulesPerKilogramKelvin;
    double latentHeatOfFusionJoulesPerKilogram =
        thermodynamics::basaltEquationOfState.latentHeatOfFusionJoulesPerKilogram;
    double thermalEmissivity = thermodynamics::basaltEquationOfState.surfaceThermalEmissivity;
    double appliedAiryElevationOffsetMeters = 0.0;

    bool operator==(const PendingMobileSurfaceFluidCell&) const = default;
};

// Compact canonical sparse inventory of unfinished mobile surface-fluid cells carried across step boundaries and
// archive save/load. Empty (zero heap overhead) whenever all surface-fluid components finish within budget.
struct PendingMobileSurfaceFluidInventory {
    // Strictly ascending unique cell indices carrying active unfinished mobile fluid.
    std::vector<PendingMobileSurfaceFluidCell> cells;
    // CSR offsets into speciesEntries (empty when cells is empty, else cells.size() + 1).
    std::vector<std::uint32_t> speciesEntryOffsets;
    // Per-cell species entries sorted strictly ascending by speciesKey within each cell slice.
    std::vector<PendingMobileSurfaceFluidSpeciesEntry> speciesEntries;

    bool operator==(const PendingMobileSurfaceFluidInventory&) const = default;
};

// Authoritative 2D high-resolution crustal shell state on Voronoi level
// L_surface = min(mantleSubdivisionLevel + 2, maximumPlanetarySubdivisionLevel).
// At production L=5 3D mantle, L_surface = 7 (163,842 Voronoi cells, ~56 km spacing, ~60 bytes/cell = ~9.8 MiB).
struct CrustalSurfaceState {
    std::uint32_t subdivisionLevel = 0U;
    std::uint32_t mantleSubdivisionLevel = 0U;
    std::uint32_t cellCount = 0U;
    std::uint64_t revision = 0U;
    double planetRadiusMeters = 0.0;

    // Quantitative strain-localization metrics (Tackley 2000; Bercovici & Ricard 2014).
    // platenessMetric = 1 - f80, where f80 is the smallest area fraction carrying 80% of integrated strain rate.
    double platenessMetric = 0.0;
    // Fraction of surface area whose local strain rate is below half the area-weighted planetary mean.
    double rigidInteriorAreaFraction = 0.0;

    // Compact 4-layer stratigraphy: [0] Basement, [1] Lower Crust, [2] Upper Crust, [3] Surface Cap.
    // layerPrimary/Secondary* act as a synchronized top-2 display summary; layerMultiSpeciesInventories
    // holds the authoritative complete species thicknesses for all cells carrying >= 2 active species.
    std::array<std::vector<float>, crustalStratigraphyLayerCount> layerThicknessMeters{};
    std::array<std::vector<std::uint8_t>, crustalStratigraphyLayerCount> layerPrimarySpeciesKeys{};
    std::array<std::vector<std::uint8_t>, crustalStratigraphyLayerCount> layerSecondarySpeciesKeys{};
    std::array<std::vector<std::uint8_t>, crustalStratigraphyLayerCount> layerSecondaryFractionBytes{};
    std::array<StratigraphyLayerMultiSpeciesInventory, crustalStratigraphyLayerCount> layerMultiSpeciesInventories{};

    // Authoritative surface elevation relative to planetary mean radius (Airy isostasy + dynamic topography).
    std::vector<float> surfaceElevationMeters;
    // Solved 2D thin-shell visco-plastic plate velocity in local (east, north) tangent coordinates.
    std::vector<float> plateVelocityEastMetersPerSecond;
    std::vector<float> plateVelocityNorthMetersPerSecond;
    // Persistent continuous strain-weakening damage D in [0, 1] (Bercovici & Ricard 2014).
    std::vector<float> plasticDamage;
    // Local second invariant of the 2D horizontal plate strain-rate tensor [1/s].
    std::vector<float> strainRateInvariantPerSecond;
    // Authoritative outer radiating surface skin temperature [K] (Stefan conductive lid + surface fluid flux).
    std::vector<float> surfaceSkinTemperatureKelvin;
    // Cumulative physically emplaced surface fluid thickness [m] on each L_surface cell.
    std::vector<float> emplacedSurfaceFluidThicknessMeters;
    // Area-averaged radiative surface heat flux [W/m^2] from emplaced/cooling surface fluid (0 when equilibrated).
    std::vector<float> surfaceFluidHeatFluxWattsPerSquareMeter;
    // Advected 2D oceanic thermal boundary-layer lithosphere thickness [m] (Parsons & Sclater 1977; Stein & Stein
    // 1992): grows by half-space/plate conductive cooling and resets at divergent spreading ridges.
    std::vector<float> thermalLithosphereThicknessMeters;
    // Conserved depleted harzburgite cratonic mantle keel thickness [m] formed strictly from differentiated melt
    // extraction, advected conservatively with plates via Zalesak FCT, and eroded by hot asthenosphere or delamination
    // (Jordan 1978; Pollack 1986; Schutt & Lesher 2006; Capitanio et al. 2020; Pearson et al. 2021).
    std::vector<float> depletedMantleKeelThicknessMeters;
    // Conserved bound H2O mass per unit surface area [kg H2O / m^2] stored per stratigraphic layer
    // ([0] Basement, [1] Lower Crust, [2] Upper Crust, [3] Surface Cap; Schmidt & Poli 1998; Hirschmann 2006),
    // initialized to 0.0F on dry planets and advected per-layer via Zalesak FCT so upper-crust water never
    // contaminates lower-crust basalt anatexis or selective mafic subduction.
    std::array<std::vector<float>, crustalStratigraphyLayerCount> layerBoundWaterMassPerSquareMeter{};
    // Cumulative H2O mass [kg] exsolved/degassed during hydrous arc magmatism and basal metabasalt anatexis.
    double totalDegassedWaterMassKilograms = 0.0;
    // Cumulative subducted/recycled H2O mass [kg] returned conservatively to the 3D upper mantle as waterComponent.
    double totalMantleRecycledWaterMassKilograms = 0.0;
    // Persistent trench-localized subducted negative-buoyancy slab mass per unit area [kg/m^2] and local tangent unit
    // pull direction (east, north) driving one-sided oceanic slab pull (Forsyth & Uyeda 1975; Conrad & Lithgow-
    // Bertelloni 2002; Turcotte & Schubert 2014 Ch. 6).
    std::vector<float> subductedSlabNegativeBuoyancyKilogramsPerSquareMeter;
    std::vector<float> subductedSlabPullDirectionEast;
    std::vector<float> subductedSlabPullDirectionNorth;
    // Persisted unfinished mobile surface-fluid state carried across step boundaries and archive save/load.
    PendingMobileSurfaceFluidInventory pendingMobileSurfaceFluid{};
    // Authoritative physical impact crater catalog (macro basins 4-300 km + per-cell mesoscale bombardment state).
    crustalImpacts::ImpactCraterCatalog impactCatalog{};
    // First-class continuous-matter provenance state (age moments + passive forward cohorts; zero physics feedback).
    CrustalProvenanceState provenanceState{};

    bool operator==(const CrustalSurfaceState&) const = default;
};

} // namespace derivean::simulation::crustalSurface
