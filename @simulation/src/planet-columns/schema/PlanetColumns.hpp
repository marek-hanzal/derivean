#pragma once

#include "atmosphere-state/schema/PlanetAtmosphereState.hpp"
#include "column-stratigraphy/schema/ColumnStratigraphyState.hpp"
#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "planet-columns/schema/BolideConservationLedger.hpp"
#include "planet-columns/schema/PlanetCoreReservoir.hpp"
#include "planet-columns/schema/PlanetParameters.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <memory>
#include <vector>

namespace derivean::simulation::planetColumns {

// Specialized 2D SoA planetary column state carried by a neutral VoronoiSphereGrid.
// Each physical subsystem reads committed column fields by position and time and emits
// conserved mass and energy updates verified atomically before commit.
struct PlanetColumns {
    std::uint64_t revision = 0U;
    std::shared_ptr<const world::voronoiSphere::VoronoiSphereGrid> grid;
    PlanetParameters parameters{};
    PlanetCoreReservoir core{};

    // --- Thermal & Magma State (per Voronoi column, size = columnCount) ---
    std::vector<double> mantleMassKilograms;
    std::vector<double> mantleTemperatureKelvin;
    std::vector<double> mantleInternalEnergyJoules;
    std::vector<double> surfaceTemperatureKelvin;
    std::vector<double> surfaceHeatFluxWattsPerSquareMeter;
    std::vector<double> basalHeatFluxWattsPerSquareMeter;
    std::vector<double> lithosphereThicknessMeters;
    std::vector<double> surfaceLiquidFraction;

    // --- Authoritative Conserved Crustal Stratigraphy & Pore Fluid Owner (Two-Tier SoA) ---
    // Single Source of Truth for solid crustal horizon masses and conserved crustal pore fluid across all Voronoi
    // columns (Moho 0 -> exposed surface activeUnitCount - 1). Hot derived 2D aggregate arrays below are refreshed
    // deterministically from stratigraphy so iterative 2D elliptic PDE solvers retain L2-cache-hot bandwidth.
    columnStratigraphy::ColumnStratigraphyState stratigraphy{};

    // --- Derived 2D Crustal Aggregates & Thermal/Isostatic Moments (refreshed deterministically from stratigraphy) ---
    std::vector<double> basaltMassKilograms;
    std::vector<double> felsicMassKilograms;
    std::vector<double> surfaceIronMassKilograms;
    std::vector<double> crustalPoreFluidMassKilograms;
    std::vector<double> cratonicKeelThicknessMeters;
    std::vector<double> crustTemperatureKelvin;
    std::vector<double> crustInternalEnergyJoules;
    std::vector<double> crustAgeSeconds;
    std::vector<double> relaxedCrustalMassPerAreaKilogramsPerSquareMeter;
    std::vector<double> waterMassKilograms;
    std::vector<double> surfaceIceMassKilograms;
    std::vector<double> surfaceIceFraction;

    // --- Rock-Cycle Lithology, Volcanic Edifices & Glacial Erosion (per Voronoi column, size = columnCount) ---
    // Siliciclastic provenance is a strict sub-partition of (basalt + felsic) so silicate/enthalpy budgets never double
    // count. crustCarbonateCarbonDioxideMassKilograms is an exact spatial partition of atmosphere crust carbonate CO2.
    std::vector<double> coarseSiliciclasticMassKilograms;
    std::vector<double> fineSiliciclasticMassKilograms;
    std::vector<double> crustCarbonateCarbonDioxideMassKilograms;
    std::vector<double> evaporiteThicknessMeters;
    std::vector<double> sedimentLithificationFraction;
    std::vector<double> maficVolcanicEdificeThicknessMeters;
    std::vector<double> felsicVolcanicEdificeThicknessMeters;
    std::vector<double> glacialErosionDepthMeters;

    // --- Pedogenic Soil, Continuous Flora & Biogenic Reef Sub-Partitions (per Voronoi column, size = columnCount) ---
    // soilRegolithMassKilograms is a strict sub-partition (coarse + fine + soil <= basalt + felsic).
    // vegetationCarbonMassKilograms is conserved living terrestrial organic carbon [kg C] (>= 0).
    // biogenicCarbonateCarbonDioxideMassKilograms is a strict sub-partition (0 <= biogenic <= crustCarbonate) [kg CO2].
    std::vector<double> soilRegolithMassKilograms;
    std::vector<double> vegetationCarbonMassKilograms;
    std::vector<double> biogenicCarbonateCarbonDioxideMassKilograms;

    // --- Derived Column Geometry (Airy + Pratt isostasy, layered GPE moments, serial thermal resistance & flexure) ---
    std::vector<double> basaltThicknessMeters;
    std::vector<double> felsicThicknessMeters;
    std::vector<double> crustalTotalThicknessMeters;
    std::vector<double> crustalTotalMassPerAreaKilogramsPerSquareMeter;
    std::vector<double> crustalAiryElevationMeters;
    std::vector<double> crustalHydrostaticMomentKilogramsPerMeter;
    std::vector<double> crustalThermalResistanceSquareMeterKelvinPerWatt;
    std::vector<double> crustalUpperHalfThermalResistanceSquareMeterKelvinPerWatt;
    std::vector<double> flexuralDeflectionMeters;
    std::vector<double> elevationMeters;

    // --- Decoupled Mantle Flow & Basal Coupling (position + time interface) ---
    std::vector<double> mantleBuoyancyPotentialKelvin;
    std::vector<double> mantleVelocityEastMetersPerSecond;
    std::vector<double> mantleVelocityNorthMetersPerSecond;

    // --- Committed Eulerian Climate Solver Warm-Starts (per Voronoi column, size = columnCount) ---
    // Persisted in committed PlanetColumns so replay, pause/restore, and 1T == NT remain bitwise identical while
    // cutting deep-time coupled climate Krylov iterations by 3x-8x.
    std::vector<float> climatePotentialTemperatureWarmStartKelvin;
    std::vector<float> oceanStreamfunctionWarmStartCubicMetersPerSecond;
    std::vector<float> moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter;

    // --- Decoupled Lithospheric Mechanics, Fracture & Plate Motion (position + time interface) ---
    std::vector<double> plateVelocityEastMetersPerSecond;
    std::vector<double> plateVelocityNorthMetersPerSecond;
    std::vector<double> strainRatePerSecond;
    std::vector<double> brittleDamage;
    std::vector<double> lithosphereFabric;
    std::vector<double> slabPullLoadKilogramsPerSquareMeter;
    std::vector<double> slabPullForceNewtonsPerMeter;
    std::vector<double> slabPullDirectionEast;
    std::vector<double> slabPullDirectionNorth;

    // --- Authoritative Deep-Time Impact Crater Catalog (sub-resolution macro craters & mesoscale fluence) ---
    crustalImpacts::ImpactCraterCatalog impactCraters{};

    // --- Authoritative Conserved Volatile & Atmospheric Gas State ---
    atmosphereState::PlanetAtmosphereState atmosphere{};

    // --- Cumulative External, Radiogenic & Mechanical-Work Mass/Energy/Momentum Ledger (exact step closure) ---
    double elapsedSeconds = 0.0;
    double mantleMechanicalDissipationRemainderJoules = 0.0;
    double cumulativeRadiatedEnergyJoules = 0.0;
    double cumulativeRadiatedEnergyCompensationJoules = 0.0;
    double cumulativeSolarInputEnergyJoules = 0.0;
    double cumulativeSolarInputEnergyCompensationJoules = 0.0;
    double cumulativeRadiogenicHeatJoules = 0.0;
    double cumulativeRadiogenicHeatCompensationJoules = 0.0;
    double cumulativeMechanicalToInternalWorkJoules = 0.0;
    double cumulativeMechanicalToInternalWorkCompensationJoules = 0.0;
    double cumulativeViscousMechanicalDissipationJoules = 0.0;
    double cumulativeViscousMechanicalDissipationCompensationJoules = 0.0;
    double cumulativeBuoyancyMechanicalWorkJoules = 0.0;
    double cumulativeBuoyancyMechanicalWorkCompensationJoules = 0.0;
    double cumulativeSegregatedCoreIronMassKilograms = 0.0;
    double cumulativeSegregatedCoreIronMassCompensationKilograms = 0.0;
    BolideConservationLedger bolideLedger{};

    [[nodiscard]] std::uint32_t columnCount() const noexcept {
        return grid ? grid->totalCellCount : 0U;
    }

    [[nodiscard]] std::size_t edgeCount() const noexcept {
        return grid ? grid->edges.size() : 0U;
    }
};

} // namespace derivean::simulation::planetColumns
