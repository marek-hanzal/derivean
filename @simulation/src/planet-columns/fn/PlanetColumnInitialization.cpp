// Cohesive PlanetColumns initializer (~265 lines): constructs SCVT spherical columns, validates parameters, partitions
// core/silicate/volatile budgets to machine precision, and equilibrates initial magma-ocean atmosphere & silicate
// vapor.
#include "planet-columns/fn/PlanetColumnInitialization.hpp"

#include "column-atmosphere/fn/MagmaOceanVolatileEquilibrium.hpp"
#include "column-impacts/fn/EvolveColumnImpacts.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/SphericalSeedFields.hpp"
#include "voronoi-sphere/constant/PlanetaryGridResolution.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>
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

std::expected<PlanetColumns, std::string> initializePlanetColumns(const PlanetParameters& parameters,
                                                                  std::stop_token cancellation) {
    if (auto valid = validatePlanetParameters(parameters); !valid) {
        return std::unexpected(std::move(valid.error()));
    }
    if (cancellation.stop_requested()) {
        return std::unexpected("Planet initialization cancelled");
    }

    const double coreMassKilograms = parameters.totalMassKilograms * parameters.ironMassFraction;
    const double nonCoreMassKilograms = parameters.totalMassKilograms - coreMassKilograms;
    const auto volatileBudget = columnAtmosphere::computeInitialVolatileInventoryBudget(
        nonCoreMassKilograms, parameters.enableAtmosphere, parameters.volatileInventoryScale);
    const double silicateMassKilograms = nonCoreMassKilograms - volatileBudget.totalVolatileMassKilograms();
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
    const std::size_t edgeCount = grid->edges.size();

    PlanetColumns columns{};
    columns.revision = 1U;
    columns.grid = std::move(grid);
    columns.parameters = parameters;
    columns.parameters.referenceRadiusMeters = referenceRadiusMeters;
    columns.parameters.surfaceGravityMetersPerSecondSquared = surfaceGravityMetersPerSecondSquared;

    const double mantleDepthMeters = std::max(referenceRadiusMeters - coreRadiusMeters, 0.0);
    const double initialAdiabaticRiseKelvin = computeMantleAdiabaticTemperatureRiseKelvin(
        parameters.initialPotentialTemperatureKelvin, surfaceGravityMetersPerSecondSquared, mantleDepthMeters);
    const double coreTemperatureKelvin = parameters.initialPotentialTemperatureKelvin + initialAdiabaticRiseKelvin +
                                         initialCoreSuperheatAboveLowerMantleKelvin;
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
    columns.solidificationTimeSeconds.assign(count, -1.0);

    columns.basaltMassKilograms.assign(count, 0.0);
    columns.felsicMassKilograms.assign(count, 0.0);
    columns.surfaceIronMassKilograms.assign(count, 0.0);
    columns.cratonicKeelThicknessMeters.assign(count, 0.0);
    columns.crustTemperatureKelvin.assign(count, parameters.initialPotentialTemperatureKelvin);
    columns.crustInternalEnergyJoules.assign(count, 0.0);
    columns.crustAgeSeconds.assign(count, 0.0);
    columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter.assign(count, 0.0);
    columns.waterMassKilograms.assign(count, 0.0);

    columns.basaltThicknessMeters.assign(count, 0.0);
    columns.felsicThicknessMeters.assign(count, 0.0);
    columns.flexuralDeflectionMeters.assign(count, 0.0);
    columns.elevationMeters.assign(count, 0.0);

    columns.mantleBuoyancyPotentialKelvin.assign(count, 0.0);
    columns.mantleVelocityEastMetersPerSecond.assign(count, 0.0);
    columns.mantleVelocityNorthMetersPerSecond.assign(count, 0.0);
    columns.basalTractionEastPascals.assign(count, 0.0);
    columns.basalTractionNorthPascals.assign(count, 0.0);

    columns.plateVelocityEastMetersPerSecond.assign(count, 0.0);
    columns.plateVelocityNorthMetersPerSecond.assign(count, 0.0);
    columns.tectonicStressPascals.assign(count, 0.0);
    columns.strainRatePerSecond.assign(count, 0.0);
    columns.brittleDamage.assign(count, 0.0);
    columns.lithosphereFabric = buildIsotropicFractalLithosphereFabric(*columns.grid, parameters.seed);
    columns.slabPullLoadKilogramsPerSquareMeter.assign(count, 0.0);
    columns.slabPullForceNewtonsPerMeter.assign(count, 0.0);
    columns.slabPullDirectionEast.assign(count, 0.0);
    columns.slabPullDirectionNorth.assign(count, 0.0);

    columns.edgeFractureTimeSeconds.assign(edgeCount, -1.0);
    columns.edgeDamage.assign(edgeCount, 0.0);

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

        const double targetBasaltMass = referenceBasaltDensityKilogramsPerCubicMeter * columnAreaSquareMeters *
                                        initialPrimordialBasaltThicknessMeters;
        const double basaltMass =
            std::min(targetBasaltMass, maximumInitialCrustSilicateMassFraction * columnSilicateMass);
        const double mantleMass = columnSilicateMass - basaltMass;

        const double columnTemperatureKelvin =
            std::max(minimumInitialPotentialTemperatureKelvin,
                     parameters.initialPotentialTemperatureKelvin + perturbationKelvin[columnIndex]);

        columns.mantleMassKilograms[columnIndex] = mantleMass;
        columns.basaltMassKilograms[columnIndex] = basaltMass;
        const double actualAreaSquareMeters = std::max(columns.grid->cellAreasSquareMeters[columnIndex], 1.0);
        columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[columnIndex] = basaltMass / actualAreaSquareMeters;
        columns.mantleTemperatureKelvin[columnIndex] = columnTemperatureKelvin;
        columns.mantleInternalEnergyJoules[columnIndex] =
            mantleMass * mantleSpecificHeatCapacityJoulesPerKilogramKelvin * columnTemperatureKelvin;

        columns.crustTemperatureKelvin[columnIndex] = columnTemperatureKelvin;
        columns.crustInternalEnergyJoules[columnIndex] =
            basaltMass * crustSpecificEnthalpyJoulesPerKilogram(columnTemperatureKelvin);
        columns.surfaceTemperatureKelvin[columnIndex] = columnTemperatureKelvin;
        columns.surfaceLiquidFraction[columnIndex] = crustLiquidFractionFromTemperature(columnTemperatureKelvin);
        columns.solidificationTimeSeconds[columnIndex] =
            columns.surfaceLiquidFraction[columnIndex] <= crustMeltPercolationThreshold ? 0.0 : -1.0;

        world::accumulate(totalMantleMassSum, mantleMass);
        world::accumulate(totalBasaltMassSum, basaltMass);
        world::accumulate(totalSurfaceAreaSum, columns.grid->cellAreasSquareMeters[columnIndex]);
        world::accumulate(weightedSurfaceTemperatureSum, solidAngle * columnTemperatureKelvin);
        world::accumulate(weightedMantleTemperatureSum, solidAngle * columnTemperatureKelvin);
        world::accumulate(weightedLiquidFractionSum, solidAngle * columns.surfaceLiquidFraction[columnIndex]);
    }

    if (parameters.enableAtmosphere) {
        const double meanSurfaceTemperature = totalSolidAngle > 0.0
                                                  ? (world::combined(weightedSurfaceTemperatureSum) / totalSolidAngle)
                                                  : parameters.initialPotentialTemperatureKelvin;
        const double meanMantleTemperature = totalSolidAngle > 0.0
                                                 ? (world::combined(weightedMantleTemperatureSum) / totalSolidAngle)
                                                 : parameters.initialPotentialTemperatureKelvin;
        const double meanLiquidFraction =
            totalSolidAngle > 0.0 ? (world::combined(weightedLiquidFractionSum) / totalSolidAngle) : 0.0;
        double initialSilicateVaporMass = 0.0;
        columns.atmosphere = columnAtmosphere::initializePlanetAtmosphereState(
            volatileBudget, world::combined(totalMantleMassSum), world::combined(totalBasaltMassSum),
            surfaceGravityMetersPerSecondSquared, std::max(world::combined(totalSurfaceAreaSum), 1.0),
            meanSurfaceTemperature, meanMantleTemperature, meanLiquidFraction, initialSilicateVaporMass);
        // Draw initial equilibrium silicate vapor conservatively out of primordial basalt crust so bulk silicate mass
        // equals silicateMassKilograms to machine precision at t = 0.
        const double totalBasaltMass = world::combined(totalBasaltMassSum);
        if (initialSilicateVaporMass > 0.0 && totalBasaltMass > 0.0) {
            const double removedFraction = std::clamp(initialSilicateVaporMass / totalBasaltMass, 0.0, 0.50);
            world::CompensatedSum actualRemovedSum{};
            for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
                const double removed = columns.basaltMassKilograms[columnIndex] * removedFraction;
                columns.basaltMassKilograms[columnIndex] -= removed;
                const double actualAreaSquareMeters = std::max(columns.grid->cellAreasSquareMeters[columnIndex], 1.0);
                columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[columnIndex] =
                    columns.basaltMassKilograms[columnIndex] / actualAreaSquareMeters;
                columns.crustInternalEnergyJoules[columnIndex] =
                    columns.basaltMassKilograms[columnIndex] *
                    crustSpecificEnthalpyJoulesPerKilogram(columns.crustTemperatureKelvin[columnIndex]);
                world::accumulate(actualRemovedSum, removed);
            }
            columns.atmosphere.atmosphericSilicateVaporMassKilograms = world::combined(actualRemovedSum);
            columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules =
                columnAtmosphere::computeVolatileReservoirTargetEnergyJoules(columns.atmosphere, meanSurfaceTemperature,
                                                                             meanMantleTemperature);
            columnAtmosphere::refreshDerivedAtmosphereState(columns.atmosphere, surfaceGravityMetersPerSecondSquared,
                                                            std::max(world::combined(totalSurfaceAreaSum), 1.0),
                                                            meanSurfaceTemperature);
        }
    }

    columnImpacts::initializeColumnImpactCatalog(columns);
    computeColumnIsostasy(columns);
    if (auto valid = validatePlanetColumnsState(columns); !valid) {
        return std::unexpected(std::move(valid.error()));
    }
    return columns;
}

} // namespace derivean::simulation::planetColumns
