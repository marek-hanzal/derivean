#pragma once

#include "atmosphere-state/schema/PlanetAtmosphereState.hpp"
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

    // --- Specialized Crustal Stratigraphy (per Voronoi column, explicit conserved masses) ---
    std::vector<double> basaltMassKilograms;
    std::vector<double> felsicMassKilograms;
    std::vector<double> surfaceIronMassKilograms;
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

    // --- Derived Column Geometry (Airy + Pratt isostasy & spherical elastic lithospheric flexure) ---
    std::vector<double> basaltThicknessMeters;
    std::vector<double> felsicThicknessMeters;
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
    std::vector<float> oceanStreamfunctionWarmStartSquareMetersPerSecond;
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

    // --- Cumulative External & Radiogenic Mass/Energy/Momentum Ledger (exact step balance closure) ---
    double cumulativeRadiatedEnergyJoules = 0.0;
    double cumulativeRadiatedEnergyCompensationJoules = 0.0;
    double cumulativeSolarInputEnergyJoules = 0.0;
    double cumulativeSolarInputEnergyCompensationJoules = 0.0;
    double cumulativeRadiogenicHeatJoules = 0.0;
    double cumulativeRadiogenicHeatCompensationJoules = 0.0;
    BolideConservationLedger bolideLedger{};

    [[nodiscard]] std::uint32_t columnCount() const noexcept {
        return grid ? grid->totalCellCount : 0U;
    }

    [[nodiscard]] std::size_t edgeCount() const noexcept {
        return grid ? grid->edges.size() : 0U;
    }
};

} // namespace derivean::simulation::planetColumns
