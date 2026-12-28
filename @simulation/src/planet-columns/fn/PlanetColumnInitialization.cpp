// Cohesive PlanetColumns initial-state constructor (274 lines): builds the neutral SCVT VoronoiSphereGrid, initializes
// conserved core/mantle/crust/volatile SoA reservoirs, seeds authoritative ColumnStratigraphy, and evaluates initial
// GPE.
#include "planet-columns/fn/PlanetColumnInitialization.hpp"

#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnDecompressionEquilibrium.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/SphericalSeedFields.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "voronoi-sphere/constant/PlanetaryGridResolution.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>
#include <utility>
#include <vector>

namespace derivean::simulation::planetColumns {

std::expected<void, std::string> validatePlanetParameters(const PlanetParameters& parameters) {
    if (parameters.subdivisionLevel < world::voronoiSphere::minimumPlanetarySubdivisionLevel ||
        parameters.subdivisionLevel > world::voronoiSphere::maximumPlanetarySubdivisionLevel) {
        return std::unexpected("Unsupported subdivision level. Choose between 1 and 7");
    }
    if (!std::isfinite(parameters.totalMassKilograms) || parameters.totalMassKilograms < minimumPlanetMassKilograms ||
        parameters.totalMassKilograms > maximumPlanetMassKilograms) {
        return std::unexpected("Planet mass must be finite and within supported terrestrial bounds");
    }
    if (!std::isfinite(parameters.ironMassFraction) || parameters.ironMassFraction < minimumIronMassFraction ||
        parameters.ironMassFraction > maximumIronMassFraction) {
        return std::unexpected("Iron mass fraction must lie in [0.05, 0.75]");
    }
    if (!std::isfinite(parameters.initialPotentialTemperatureKelvin) ||
        parameters.initialPotentialTemperatureKelvin < minimumInitialPotentialTemperatureKelvin ||
        parameters.initialPotentialTemperatureKelvin > maximumInitialPotentialTemperatureKelvin) {
        return std::unexpected("Initial potential temperature must lie in [300, 6000] K");
    }
    if (!std::isfinite(parameters.mixingAmplitude) || parameters.mixingAmplitude < 0.0 ||
        parameters.mixingAmplitude > 1.0) {
        return std::unexpected("Mixing amplitude must lie in [0, 1]");
    }
    if (!std::isfinite(parameters.presentSolarConstantWattsPerSquareMeter) ||
        parameters.presentSolarConstantWattsPerSquareMeter < 0.0) {
        return std::unexpected("Solar constant must be finite and nonnegative");
    }
    if (!std::isfinite(parameters.volatileInventoryScale) || parameters.volatileInventoryScale < 0.0 ||
        parameters.volatileInventoryScale > 10.0) {
        return std::unexpected("Volatile inventory scale must lie in [0, 10]");
    }
    return {};
}

std::expected<AllocatedPlanetColumns, std::string> allocateInitialPlanetColumns(const PlanetParameters& parameters,
                                                                                double totalVolatileMassKilograms,
                                                                                std::stop_token cancellation) {
    if (auto valid = validatePlanetParameters(parameters); !valid) {
        return std::unexpected(std::move(valid.error()));
    }
    if (cancellation.stop_requested()) {
        return std::unexpected("Planet initialization cancelled");
    }

    const double coreMassKilograms = parameters.totalMassKilograms * parameters.ironMassFraction;
    const double nonCoreMassKilograms = parameters.totalMassKilograms - coreMassKilograms;
    if (!std::isfinite(totalVolatileMassKilograms) || totalVolatileMassKilograms < 0.0 ||
        totalVolatileMassKilograms >= nonCoreMassKilograms) {
        return std::unexpected("Total volatile mass must be finite, nonnegative, and below planetary silicate mass");
    }
    const double silicateMassKilograms = nonCoreMassKilograms - totalVolatileMassKilograms;
    const double coreVolumeCubicMeters = coreMassKilograms / meanCompressedCoreDensityKilogramsPerCubicMeter;
    const double silicateVolumeCubicMeters = nonCoreMassKilograms / meanCompressedSilicateDensityKilogramsPerCubicMeter;
    const double totalVolumeCubicMeters = coreVolumeCubicMeters + silicateVolumeCubicMeters;
    const double coreRadiusMeters = std::cbrt((3.0 * coreVolumeCubicMeters) / (4.0 * std::numbers::pi));
    const double referenceRadiusMeters = std::cbrt((3.0 * totalVolumeCubicMeters) / (4.0 * std::numbers::pi));
    const double surfaceGravityMetersPerSecondSquared =
        gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared * parameters.totalMassKilograms /
        (referenceRadiusMeters * referenceRadiusMeters);

    auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(parameters.subdivisionLevel,
                                                                                        referenceRadiusMeters);
    if (!grid || grid->totalCellCount == 0U) {
        return std::unexpected("Failed to build neutral VoronoiSphereGrid");
    }
    if (cancellation.stop_requested()) {
        return std::unexpected("Planet initialization cancelled");
    }

    const std::uint32_t count = grid->totalCellCount;

    PlanetColumns columns{};
    columns.revision = 1U;
    columns.grid = std::move(grid);
    columns.parameters = parameters;
    columns.parameters.referenceRadiusMeters = referenceRadiusMeters;
    columns.parameters.surfaceGravityMetersPerSecondSquared = surfaceGravityMetersPerSecondSquared;

    const double mantleDepthMeters = std::max(referenceRadiusMeters - coreRadiusMeters, 0.0);
    // Anchor core CMB superheat and primordial mafic crust equilibrium to the post-magma-ocean rheological lock-up
    // potential temperature (Costa et al. 2009; Labrosse 2015; Nimmo 2015; Herzberg, Condie & Korenaga 2010; Korenaga
    // 2008): eliminates the frozen +1,320 K pre-quench CMB superheat jump and metastable 7 km -> 25 km basalt mismatch
    // while keeping cool/modern initializations (T_p <= T_lockup) strictly unaltered.
    const double postQuenchReferenceMantleTemperatureKelvin =
        std::min(parameters.initialPotentialTemperatureKelvin, computePostMagmaOceanMantleLockupTemperatureKelvin());
    const double initialAdiabaticRiseKelvin = computeMantleAdiabaticTemperatureRiseKelvin(
        postQuenchReferenceMantleTemperatureKelvin, surfaceGravityMetersPerSecondSquared, mantleDepthMeters);
    const double coreTemperatureKelvin = postQuenchReferenceMantleTemperatureKelvin + initialAdiabaticRiseKelvin +
                                         initialCoreSuperheatAboveLowerMantleKelvin;
    const double equilibriumPrimordialBasaltMeters = computeAdiabaticDecompressionMeltMeters(
        postQuenchReferenceMantleTemperatureKelvin, initialPrimordialRidgeLidThicknessMeters, 0.0, 0.0,
        surfaceGravityMetersPerSecondSquared);
    const double primordialBasaltThicknessMeters =
        std::clamp(equilibriumPrimordialBasaltMeters, initialPrimordialBasaltThicknessMeters,
                   maximumPrimordialBasaltThicknessMeters);
    columns.core = PlanetCoreReservoir{
        .massKilograms = coreMassKilograms,
        .radiusMeters = coreRadiusMeters,
        .temperatureKelvin = coreTemperatureKelvin,
        .specificHeatCapacityJoulesPerKilogramKelvin = coreSpecificHeatCapacityJoulesPerKilogramKelvin,
        .internalEnergyJoules =
            coreMassKilograms * coreSpecificHeatCapacityJoulesPerKilogramKelvin * coreTemperatureKelvin,
    };

    columns.mantleMassKilograms.assign(count, 0.0);
    columns.mantleTemperatureKelvin.assign(count, parameters.initialPotentialTemperatureKelvin);
    columns.mantleInternalEnergyJoules.assign(count, 0.0);
    columns.surfaceTemperatureKelvin.assign(count, parameters.initialPotentialTemperatureKelvin);
    columns.surfaceHeatFluxWattsPerSquareMeter.assign(count, 0.0);
    columns.basalHeatFluxWattsPerSquareMeter.assign(count, 0.0);
    columns.lithosphereThicknessMeters.assign(count, minimumLithosphereThicknessMeters);
    columns.surfaceLiquidFraction.assign(count, 0.0);

    columnStratigraphy::initializeColumnStratigraphyState(columns.stratigraphy, count, 1U);

    columns.basaltMassKilograms.assign(count, 0.0);
    columns.felsicMassKilograms.assign(count, 0.0);
    columns.surfaceIronMassKilograms.assign(count, 0.0);
    columns.crustalPoreFluidMassKilograms.assign(count, 0.0);
    columns.cratonicKeelThicknessMeters.assign(count, 0.0);
    columns.crustTemperatureKelvin.assign(count, parameters.initialPotentialTemperatureKelvin);
    columns.crustInternalEnergyJoules.assign(count, 0.0);
    columns.crustAgeSeconds.assign(count, 0.0);
    columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter.assign(count, 0.0);
    columns.waterMassKilograms.assign(count, 0.0);
    columns.surfaceIceMassKilograms.assign(count, 0.0);
    columns.surfaceIceFraction.assign(count, 0.0);

    columns.coarseSiliciclasticMassKilograms.assign(count, 0.0);
    columns.fineSiliciclasticMassKilograms.assign(count, 0.0);
    columns.crustCarbonateCarbonDioxideMassKilograms.assign(count, 0.0);
    columns.evaporiteThicknessMeters.assign(count, 0.0);
    columns.sedimentLithificationFraction.assign(count, 0.0);
    columns.maficVolcanicEdificeThicknessMeters.assign(count, 0.0);
    columns.felsicVolcanicEdificeThicknessMeters.assign(count, 0.0);
    columns.glacialErosionDepthMeters.assign(count, 0.0);
    columns.soilRegolithMassKilograms.assign(count, 0.0);
    columns.vegetationCarbonMassKilograms.assign(count, 0.0);
    columns.biogenicCarbonateCarbonDioxideMassKilograms.assign(count, 0.0);

    columns.basaltThicknessMeters.assign(count, 0.0);
    columns.felsicThicknessMeters.assign(count, 0.0);
    columns.crustalTotalThicknessMeters.assign(count, 0.0);
    columns.crustalTotalMassPerAreaKilogramsPerSquareMeter.assign(count, 0.0);
    columns.crustalAiryElevationMeters.assign(count, 0.0);
    columns.crustalHydrostaticMomentKilogramsPerMeter.assign(count, 0.0);
    columns.crustalThermalResistanceSquareMeterKelvinPerWatt.assign(count, 0.0);
    columns.crustalUpperHalfThermalResistanceSquareMeterKelvinPerWatt.assign(count, 0.0);
    columns.flexuralDeflectionMeters.assign(count, 0.0);
    columns.elevationMeters.assign(count, 0.0);

    columns.mantleBuoyancyPotentialKelvin.assign(count, 0.0);
    columns.mantleVelocityEastMetersPerSecond.assign(count, 0.0);
    columns.mantleVelocityNorthMetersPerSecond.assign(count, 0.0);

    columns.climatePotentialTemperatureWarmStartKelvin.assign(count, 0.0F);
    columns.oceanStreamfunctionWarmStartCubicMetersPerSecond.assign(count, 0.0F);
    columns.moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter.assign(count, 0.0F);

    columns.plateVelocityEastMetersPerSecond.assign(count, 0.0);
    columns.plateVelocityNorthMetersPerSecond.assign(count, 0.0);
    columns.strainRatePerSecond.assign(count, 0.0);
    columns.brittleDamage.assign(count, 0.0);
    columns.lithosphereFabric = buildIsotropicFractalLithosphereFabric(*columns.grid, parameters.seed);
    columns.slabPullLoadKilogramsPerSquareMeter.assign(count, 0.0);
    columns.slabPullForceNewtonsPerMeter.assign(count, 0.0);
    columns.slabPullDirectionEast.assign(count, 0.0);
    columns.slabPullDirectionNorth.assign(count, 0.0);

    world::CompensatedSum solidAngleSum{};
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        world::accumulate(solidAngleSum, columns.grid->cellSolidAnglesSteradians[columnIndex]);
    }
    const double totalSolidAngle = world::combined(solidAngleSum);

    const std::vector<double> perturbationKelvin = buildIsotropicThermalPerturbationKelvin(
        *columns.grid, parameters.seed, parameters.mixingAmplitude * initialThermalPerturbationAmplitudeScaleKelvin,
        totalSolidAngle);

    const double baseSurfaceArea = 4.0 * std::numbers::pi * referenceRadiusMeters * referenceRadiusMeters;
    world::CompensatedSum totalMantleMassSum{};
    world::CompensatedSum totalBasaltMassSum{};
    world::CompensatedSum totalSurfaceAreaSum{};
    world::CompensatedSum weightedSurfaceTemperatureSum{};
    world::CompensatedSum weightedMantleTemperatureSum{};
    world::CompensatedSum weightedLiquidFractionSum{};
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        const double solidAngle = columns.grid->cellSolidAnglesSteradians[columnIndex];
        const double solidAngleFraction = solidAngle / totalSolidAngle;
        const double columnSilicateMass = silicateMassKilograms * solidAngleFraction;
        const double columnAreaSquareMeters = baseSurfaceArea * solidAngleFraction;

        const double targetBasaltMass =
            referenceBasaltDensityKilogramsPerCubicMeter * columnAreaSquareMeters * primordialBasaltThicknessMeters;
        const double basaltMass =
            std::min(targetBasaltMass, maximumInitialCrustSilicateMassFraction * columnSilicateMass);
        const double mantleMass = columnSilicateMass - basaltMass;

        const double columnTemperatureKelvin =
            std::max(minimumInitialPotentialTemperatureKelvin,
                     parameters.initialPotentialTemperatureKelvin + perturbationKelvin[columnIndex]);

        columns.mantleMassKilograms[columnIndex] = mantleMass;
        const double actualAreaSquareMeters = std::max(columns.grid->cellAreasSquareMeters[columnIndex], 1.0);
        if (basaltMass > 0.0) {
            columnStratigraphy::StratigraphicHorizonUnit primordialBasalt{};
            primordialBasalt.maficSilicateMassPerAreaKilogramsPerSquareMeter = basaltMass / actualAreaSquareMeters;
            primordialBasalt.porosityFraction = columnStratigraphy::intrusiveCrystallineInitialPorosityFraction;
            primordialBasalt.cementationFraction = 1.0F;
            columnStratigraphy::writeStratigraphicHorizonUnit(columns.stratigraphy, columnIndex, 0U, primordialBasalt);
            columns.stratigraphy.activeUnitCount[columnIndex] = 1U;
        }
        columns.crustTemperatureKelvin[columnIndex] = columnTemperatureKelvin;
        refreshColumnDerivedAggregatesFromStratigraphy(columns, columnIndex);
        columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[columnIndex] =
            columns.basaltMassKilograms[columnIndex] / actualAreaSquareMeters;
        columns.mantleTemperatureKelvin[columnIndex] = columnTemperatureKelvin;
        columns.mantleInternalEnergyJoules[columnIndex] =
            mantleMass * mantleSpecificEnthalpyJoulesPerKilogram(columnTemperatureKelvin);

        columns.crustInternalEnergyJoules[columnIndex] =
            columns.basaltMassKilograms[columnIndex] * crustSpecificEnthalpyJoulesPerKilogram(columnTemperatureKelvin);
        columns.surfaceTemperatureKelvin[columnIndex] = columnTemperatureKelvin;
        columns.surfaceLiquidFraction[columnIndex] = crustLiquidFractionFromTemperature(columnTemperatureKelvin);

        world::accumulate(totalMantleMassSum, mantleMass);
        world::accumulate(totalBasaltMassSum, columns.basaltMassKilograms[columnIndex]);
        world::accumulate(totalSurfaceAreaSum, columns.grid->cellAreasSquareMeters[columnIndex]);
        world::accumulate(weightedSurfaceTemperatureSum, solidAngle * columnTemperatureKelvin);
        world::accumulate(weightedMantleTemperatureSum, solidAngle * columnTemperatureKelvin);
        world::accumulate(weightedLiquidFractionSum, solidAngle * columns.surfaceLiquidFraction[columnIndex]);
    }

    AllocatedPlanetColumns allocated{};
    allocated.columns = std::move(columns);
    allocated.totalMantleMassKilograms = world::combined(totalMantleMassSum);
    allocated.totalBasaltMassKilograms = world::combined(totalBasaltMassSum);
    allocated.totalSurfaceAreaSquareMeters = std::max(world::combined(totalSurfaceAreaSum), 1.0);
    allocated.meanSurfaceTemperatureKelvin = totalSolidAngle > 0.0
                                                 ? (world::combined(weightedSurfaceTemperatureSum) / totalSolidAngle)
                                                 : parameters.initialPotentialTemperatureKelvin;
    allocated.meanMantleTemperatureKelvin = totalSolidAngle > 0.0
                                                ? (world::combined(weightedMantleTemperatureSum) / totalSolidAngle)
                                                : parameters.initialPotentialTemperatureKelvin;
    allocated.meanSurfaceLiquidFraction =
        totalSolidAngle > 0.0 ? (world::combined(weightedLiquidFractionSum) / totalSolidAngle) : 0.0;
    return allocated;
}

} // namespace derivean::simulation::planetColumns
