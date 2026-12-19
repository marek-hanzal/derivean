#include "planet-columns/fn/PlanetColumnInitialization.hpp"

#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "voronoi-sphere/constant/PlanetaryGridResolution.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::planetColumns {
namespace {

[[nodiscard]] std::uint64_t splitMix64(std::uint64_t& state) noexcept {
    state += 0x9e3779b97f4a7c15ULL;
    std::uint64_t mixed = state;
    mixed = (mixed ^ (mixed >> 30U)) * 0xbf58476d1ce4e5b9ULL;
    mixed = (mixed ^ (mixed >> 27U)) * 0x94d049bb133111ebULL;
    return mixed ^ (mixed >> 31U);
}

[[nodiscard]] double uniformSignedUnit(std::uint64_t& state) noexcept {
    const double unit = static_cast<double>(splitMix64(state) >> 11U) * (1.0 / 9007199254740992.0);
    return unit * 2.0 - 1.0;
}

// Smooth, deterministic, low-degree (l = 2..4) spherical harmonic thermal perturbation for seeded runs.
[[nodiscard]] double evaluateLowDegreeHarmonicBasis(const core::Vector3Double& direction,
                                                    const std::array<double, 9U>& coefficients) noexcept {
    const double x = direction.coordinateX;
    const double y = direction.coordinateY;
    const double z = direction.coordinateZ;
    // Degree 2 real spherical harmonics (5 modes) + degree 3 modes (4 modes): large-scale planetary convective seeds.
    const double mode0 = 3.0 * y * y - 1.0;
    const double mode1 = x * y;
    const double mode2 = y * z;
    const double mode3 = x * x - z * z;
    const double mode4 = x * z;
    const double mode5 = y * (5.0 * y * y - 3.0);
    const double mode6 = x * (5.0 * y * y - 1.0);
    const double mode7 = z * (5.0 * y * y - 1.0);
    const double mode8 = x * z * y;
    return coefficients[0] * mode0 + coefficients[1] * mode1 + coefficients[2] * mode2 + coefficients[3] * mode3 +
           coefficients[4] * mode4 + 0.5 * coefficients[5] * mode5 + 0.5 * coefficients[6] * mode6 +
           0.5 * coefficients[7] * mode7 + 0.5 * coefficients[8] * mode8;
}

} // namespace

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
    const double silicateMassKilograms = parameters.totalMassKilograms - coreMassKilograms;
    const double coreVolumeCubicMeters = coreMassKilograms / meanCompressedCoreDensityKilogramsPerCubicMeter;
    const double silicateVolumeCubicMeters =
        silicateMassKilograms / meanCompressedSilicateDensityKilogramsPerCubicMeter;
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

    const double coreTemperatureKelvin =
        parameters.initialPotentialTemperatureKelvin + initialCoreTemperatureExcessKelvin;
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
    columns.cratonicKeelThicknessMeters.assign(count, 0.0);
    columns.crustTemperatureKelvin.assign(count, parameters.initialPotentialTemperatureKelvin);
    columns.crustInternalEnergyJoules.assign(count, 0.0);
    columns.crustAgeSeconds.assign(count, 0.0);
    columns.waterMassKilograms.assign(count, 0.0);

    columns.basaltThicknessMeters.assign(count, 0.0);
    columns.felsicThicknessMeters.assign(count, 0.0);
    columns.elevationMeters.assign(count, 0.0);

    columns.mantleVelocityEastMetersPerSecond.assign(count, 0.0);
    columns.mantleVelocityNorthMetersPerSecond.assign(count, 0.0);
    columns.basalTractionEastPascals.assign(count, 0.0);
    columns.basalTractionNorthPascals.assign(count, 0.0);

    columns.plateVelocityEastMetersPerSecond.assign(count, 0.0);
    columns.plateVelocityNorthMetersPerSecond.assign(count, 0.0);
    columns.tectonicStressPascals.assign(count, 0.0);
    columns.strainRatePerSecond.assign(count, 0.0);
    columns.brittleDamage.assign(count, 0.0);
    columns.slabPullLoadKilogramsPerSquareMeter.assign(count, 0.0);
    columns.slabPullDirectionEast.assign(count, 0.0);
    columns.slabPullDirectionNorth.assign(count, 0.0);

    columns.edgeFractureTimeSeconds.assign(edgeCount, -1.0);
    columns.edgeElasticStrain.assign(edgeCount, 0.0);
    columns.edgeDamage.assign(edgeCount, 0.0);

    world::CompensatedSum solidAngleSum{};
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        world::accumulate(solidAngleSum, columns.grid->cellSolidAnglesSteradians[columnIndex]);
    }
    const double totalSolidAngle = world::combined(solidAngleSum);

    std::vector<double> perturbationKelvin(count, 0.0);
    if (parameters.seed != 0U && parameters.mixingAmplitude > 0.0) {
        std::uint64_t randomState = parameters.seed ^ 0xa0761d6478bd642fULL;
        std::array<double, 9U> coefficients{};
        for (double& coefficient : coefficients) {
            coefficient = uniformSignedUnit(randomState);
        }
        double maximumAbsoluteRaw = 0.0;
        world::CompensatedSum weightedRawSum{};
        for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
            const double rawValue =
                evaluateLowDegreeHarmonicBasis(columns.grid->cellDirections[columnIndex], coefficients);
            perturbationKelvin[columnIndex] = rawValue;
            world::accumulate(weightedRawSum, columns.grid->cellSolidAnglesSteradians[columnIndex] * rawValue);
        }
        const double meanRaw = totalSolidAngle > 0.0 ? (world::combined(weightedRawSum) / totalSolidAngle) : 0.0;
        for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
            perturbationKelvin[columnIndex] -= meanRaw;
            maximumAbsoluteRaw = std::max(maximumAbsoluteRaw, std::abs(perturbationKelvin[columnIndex]));
        }
        const double scaleKelvin =
            maximumAbsoluteRaw > 0.0
                ? (parameters.mixingAmplitude * initialThermalPerturbationAmplitudeScaleKelvin / maximumAbsoluteRaw)
                : 0.0;
        for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
            perturbationKelvin[columnIndex] *= scaleKelvin;
        }
    }

    const double baseSurfaceArea = 4.0 * std::numbers::pi * referenceRadiusMeters * referenceRadiusMeters;
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        const double solidAngleFraction = columns.grid->cellSolidAnglesSteradians[columnIndex] / totalSolidAngle;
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
    }

    computeColumnIsostasy(columns);
    if (auto valid = validatePlanetColumnsState(columns); !valid) {
        return std::unexpected(std::move(valid.error()));
    }
    return columns;
}

} // namespace derivean::simulation::planetColumns
