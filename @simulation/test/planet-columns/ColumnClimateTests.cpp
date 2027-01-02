// Cohesive Milestone 3 column-climate verification suite covering the deterministic sparse Voronoi BiCGSTAB PDE
// solver, non-symmetric spherical multigrid preconditioner, intra-step transfer cache invalidation, environmental lapse
// rate and cryosphere laws, 2D Matsuno-Gill surface winds, spherical Stommel-Ekman ocean gyres, coupled 2D lateral heat
// transport, and conservative 2D advective moisture transport (750 lines).
#include "SimulationTestSupport.hpp"
#include "planet-columns/ColumnClimateCacheTests.hpp"
#include "planet-columns/ColumnClimateHeatTests.hpp"
#include "planet-columns/ColumnClimateMoistureTests.hpp"
#include "planet-columns/ColumnClimateMultigridTests.hpp"

#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "column-climate/fn/EvaluateEnvironmentalLapseRate.hpp"
#include "column-climate/fn/EvaluatePlanetaryOceanCirculation.hpp"
#include "column-climate/fn/EvaluateTwoDimensionalSurfaceWind.hpp"
#include "column-climate/fn/SolveSparseVoronoiLinearSystem.hpp"
#include "column-climate/fn/VoronoiDualEdgeTopology.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <numbers>
#include <vector>

namespace derivean::simulation::test {
namespace {

using namespace columnClimate;

[[nodiscard]] double computeEastLongitudeDegrees(const core::Vector3Double& direction) noexcept {
    // Local east tangent is northPoleAxis x direction, so geographic east longitude is atan2(-z, x).
    return std::atan2(-direction.coordinateZ, direction.coordinateX) * (180.0 / std::numbers::pi);
}

[[nodiscard]] double computeLatitudeDegrees(const core::Vector3Double& direction) noexcept {
    return std::asin(std::clamp(direction.coordinateY, -1.0, 1.0)) * (180.0 / std::numbers::pi);
}

[[nodiscard]] bool isEasternOceanBoundaryCell(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                              std::span<const std::uint8_t> activeOceanMask, std::uint32_t cellIndex,
                                              double longitudeDegrees) noexcept {
    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t neighborIndex = grid.cellNeighborIndices[cellIndex][slot];
        if (neighborIndex < grid.totalCellCount && activeOceanMask[neighborIndex] == 0U &&
            computeEastLongitudeDegrees(grid.cellDirections[neighborIndex]) > longitudeDegrees) {
            return true;
        }
    }
    return false;
}

[[nodiscard]] double computeMaximumRelativeFluxDivergence(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                          std::span<const double> edgeFluxes) noexcept {
    double maximumFluxMagnitude = 0.0;
    for (double flux : edgeFluxes) {
        maximumFluxMagnitude = std::max(maximumFluxMagnitude, std::abs(flux));
    }
    if (!(maximumFluxMagnitude > 0.0)) {
        return 0.0;
    }
    double maximumDivergence = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        double divergence = 0.0;
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
            divergence += static_cast<double>(grid.cellIncidentEdgeSigns[cellIndex][slot]) * edgeFluxes[edgeIndex];
        }
        maximumDivergence = std::max(maximumDivergence, std::abs(divergence));
    }
    return maximumDivergence / maximumFluxMagnitude;
}

[[nodiscard]] std::expected<planetColumns::PlanetColumns, std::string> buildTemperateEarthTestPlanet(
    std::uint32_t subdivisionLevel) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = subdivisionLevel;
    parameters.enableAtmosphere = true;
    parameters.uniformInsolationControl = false;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    if (!initialized) {
        return std::unexpected(initialized.error());
    }
    auto columns = std::move(*initialized);
    columns.atmosphere.surfacePressurePascals = 101'325.0;
    columns.atmosphere.meanMolarMassKilogramsPerMole = 0.0289647;
    columns.atmosphere.waterVaporPartialPressurePascals = 1200.0;
    columns.atmosphere.effectiveBondAlbedo = 0.30;
    columns.atmosphere.infraredOpticalDepth = 1.0;
    columns.atmosphere.greenhouseBlanketingFactor = 1.65;
    std::fill(columns.surfaceLiquidFraction.begin(), columns.surfaceLiquidFraction.end(), 0.0);
    std::fill(columns.surfaceIceFraction.begin(), columns.surfaceIceFraction.end(), 0.0);
    std::fill(columns.surfaceIceMassKilograms.begin(), columns.surfaceIceMassKilograms.end(), 0.0);
    return columns;
}

void checkSparseSolverAndLapseLaws(int& failures) {
    // 1. Sparse Voronoi BiCGSTAB accuracy on non-symmetric Y_1^0 / Y_2^0 advection-diffusion, zero RHS, and 1T == 4T.
    constexpr double earthRadiusMeters = 6.371e6;
    const auto grid = world::voronoiSphere::buildVoronoiSphereGridForSubdivisionLevel(3U, earthRadiusMeters);
    const auto topology = acquireVoronoiDualEdgeTopology(grid);
    const std::uint32_t cellCount = grid.totalCellCount;

    std::vector<double> exactSolution(cellCount, 0.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double sineLatitude = grid.cellDirections[cellIndex].coordinateY;
        const double secondLegendre = 0.5 * (3.0 * sineLatitude * sineLatitude - 1.0);
        exactSolution[cellIndex] = 2.0 * sineLatitude + 1.5 * secondLegendre;
    }

    // Build non-symmetric advection-diffusion M-matrix: (A_i - L^2 Laplacian - beta d/dx_east) u = b.
    constexpr double smoothingLengthMeters = 1.5e6;
    constexpr double lengthSquared = smoothingLengthMeters * smoothingLengthMeters;
    const double rossbyScale = 0.35 * lengthSquared / earthRadiusMeters;
    SparseVoronoiLinearSystem system{};
    system.resize(cellCount);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double cellArea = grid.cellAreasSquareMeters[cellIndex];
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        system.neighborCounts[cellIndex] = neighborCount;
        double diagonal = cellArea;
        auto& row = system.offDiagonalRows[cellIndex];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
            const std::int8_t incidentSign = grid.cellIncidentEdgeSigns[cellIndex][slot];
            const auto& edge = grid.edges[edgeIndex];
            const auto& dualEdge = topology->edges[edgeIndex];
            const std::uint32_t neighborIndex =
                (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
            const double diffusion = lengthSquared * dualEdge.edgeLengthOverCenterDistance;
            const double advection =
                static_cast<double>(incidentSign) * rossbyScale * dualEdge.deltaSineLatitudeStartMinusEnd;
            diagonal += diffusion + std::max(advection, 0.0);
            row.neighborCellIndices[slot] = neighborIndex;
            row.offDiagonalWeights[slot] = -diffusion + std::min(advection, 0.0);
        }
        system.padUnusedNeighborSlots(cellIndex, neighborCount);
        system.diagonalWeights[cellIndex] = diagonal;
        double rightHandSide = diagonal * exactSolution[cellIndex];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            rightHandSide += row.offDiagonalWeights[slot] * exactSolution[row.neighborCellIndices[slot]];
        }
        system.rightHandSide[cellIndex] = rightHandSide;
    }

    std::vector<double> solutionSingle;
    std::vector<double> solutionMulti;
    core::WorkQueue workQueue(4U);
    const auto resultSingle = solveSparseVoronoiLinearSystem(system, solutionSingle, false, nullptr, 1.0e-10, 500U);
    const auto resultMulti = solveSparseVoronoiLinearSystem(system, solutionMulti, false, &workQueue, 1.0e-10, 500U);

    double maximumAbsoluteError = 0.0;
    double maximumExactValue = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        maximumAbsoluteError =
            std::max(maximumAbsoluteError, std::abs(solutionSingle[cellIndex] - exactSolution[cellIndex]));
        maximumExactValue = std::max(maximumExactValue, std::abs(exactSolution[cellIndex]));
    }
    const double relativeSolutionError = maximumAbsoluteError / std::max(maximumExactValue, 1.0e-12);

    // Zero RHS with stale warm-start must return exact bitwise 0.0 in 0 iterations.
    SparseVoronoiLinearSystem zeroSystem = system;
    std::fill(zeroSystem.rightHandSide.begin(), zeroSystem.rightHandSide.end(), 0.0);
    std::vector<double> zeroSolution(cellCount, 42.5);
    const auto zeroResult = solveSparseVoronoiLinearSystem(zeroSystem, zeroSolution, true, &workQueue);
    bool allZeroBitwise = zeroResult.converged && zeroResult.iterations == 0U;
    for (double value : zeroSolution) {
        allZeroBitwise &= (value == 0.0);
    }

    // Non-finite (NaN) RHS must return converged == false with zeroed solution (never falsely claim convergence).
    SparseVoronoiLinearSystem nonFiniteSystem = system;
    nonFiniteSystem.rightHandSide[0] = std::numeric_limits<double>::quiet_NaN();
    std::vector<double> nonFiniteSolution(cellCount, 7.0);
    const auto nonFiniteResult = solveSparseVoronoiLinearSystem(nonFiniteSystem, nonFiniteSolution, true, &workQueue);
    bool nonFiniteRejectedCleanly = !nonFiniteResult.converged;
    for (double value : nonFiniteSolution) {
        nonFiniteRejectedCleanly &= (value == 0.0);
    }

    // Continuous analytical Y_2^0 screened-Helmholtz check on L3: (1 + 6 * (L/R)^2) Y_2^0 = Y_2^0.
    std::vector<double> secondHarmonic(cellCount, 0.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double sineLatitude = grid.cellDirections[cellIndex].coordinateY;
        secondHarmonic[cellIndex] = 0.5 * (3.0 * sineLatitude * sineLatitude - 1.0);
    }
    SparseVoronoiLinearSystem helmholtzSystem{};
    assembleScreenedHelmholtzVoronoiSystem(grid, *topology, smoothingLengthMeters, secondHarmonic, helmholtzSystem);
    std::vector<double> helmholtzSolution;
    const auto helmholtzResult = solveSparseVoronoiLinearSystem(helmholtzSystem, helmholtzSolution, false, &workQueue);
    const double expectedGain =
        1.0 / (1.0 + 6.0 * (smoothingLengthMeters / earthRadiusMeters) * (smoothingLengthMeters / earthRadiusMeters));
    double maximumEigenmodeError = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        maximumEigenmodeError = std::max(
            maximumEigenmodeError, std::abs(helmholtzSolution[cellIndex] - expectedGain * secondHarmonic[cellIndex]));
    }

    // Environmental lapse rate, elevation greenhouse attenuation, and shared cryosphere helper.
    const double wetEarthLapseRate =
        evaluateAtmosphericEnvironmentalLapseRateKelvinPerMeter(9.80665, 1004.0, 101'325.0, 0.70);
    const double dryEarthLapseRate =
        evaluateAtmosphericEnvironmentalLapseRateKelvinPerMeter(9.80665, 1004.0, 101'325.0, 0.0);
    const double vacuumLapseRate = evaluateAtmosphericEnvironmentalLapseRateKelvinPerMeter(9.80665, 1004.0, 0.0, 0.70);
    const double mountainGreenhouse = evaluateLocalGreenhouseFactor(1.65, 4000.0, wetEarthLapseRate, 288.0);
    const double mountainCooling = evaluateElevationLapseCoolingKelvin(1.65, 4000.0, wetEarthLapseRate, 288.0);
    const double vacuumCooling = evaluateElevationLapseCoolingKelvin(1.0, 4000.0, wetEarthLapseRate, 288.0);
    const double seaLevelCooling = evaluateElevationLapseCoolingKelvin(1.65, 0.0, wetEarthLapseRate, 288.0);
    const auto alpineCryosphere = evaluateTerrestrialCryosphereEquilibrium(
        255.0, 0.80 / chronology::secondsPerJulianYear, 0.05 / chronology::secondsPerJulianYear);
    const auto warmCryosphere = evaluateTerrestrialCryosphereEquilibrium(290.0, 1.50 / chronology::secondsPerJulianYear,
                                                                         0.50 / chronology::secondsPerJulianYear);

    if (currentTest.verbose) {
        std::printf("  [columnClimate-solver] iters=%u relRes=%.3e relErr=%.3e eigenErr=%.4f wetLapse=%.5f K/m "
                    "dryLapse=%.5f K/m mtnCool=%.2f K\n",
                    resultSingle.iterations, resultSingle.relativeResidual, relativeSolutionError,
                    maximumEigenmodeError, wetEarthLapseRate, dryEarthLapseRate, mountainCooling);
    }
    requireSimulationCondition(
        failures,
        resultSingle.converged && resultMulti.converged && relativeSolutionError < 1.0e-7 &&
            solutionSingle == solutionMulti && allZeroBitwise && nonFiniteRejectedCleanly &&
            helmholtzResult.converged && maximumEigenmodeError < 0.02,
        "Sparse Voronoi BiCGSTAB converges on non-symmetric Y10/Y20 advection-diffusion (< 1e-7), zeroes on zero RHS, "
        "rejects non-finite RHS, matches analytical Y20 Helmholtz eigenvalue, and preserves 1T == 4T bitwise parity");
    requireSimulationCondition(
        failures,
        wetEarthLapseRate > 0.0063 && wetEarthLapseRate < 0.0066 && dryEarthLapseRate > wetEarthLapseRate &&
            dryEarthLapseRate <= maximumEnvironmentalLapseRateKelvinPerMeter && vacuumLapseRate == 0.0 &&
            mountainGreenhouse >= 1.0 && mountainGreenhouse < 1.65 && mountainCooling > 20.0 &&
            mountainCooling < 27.0 && vacuumCooling == 0.0 && seaLevelCooling == 0.0 &&
            alpineCryosphere.equilibriumSnowIceFraction > 0.7f && alpineCryosphere.equilibriumGlacierFraction > 0.4f &&
            warmCryosphere.equilibriumSnowIceFraction == 0.0f,
        "WP0 environmental lapse rate (~6.45 K/km wet Earth, exact 0 in vacuum), elevation greenhouse cooling, and "
        "shared cryosphere helper satisfy physical bounds");
}

void checkTwoDimensionalMatsunoGillSurfaceWind(int& failures) {
    auto built = buildTemperateEarthTestPlanet(3U);
    requireSimulationCondition(failures, built.has_value(), "2D surface wind test planet initializes");
    if (!built) {
        return;
    }
    auto columns = std::move(*built);
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;

    // Ocean in longitude [-60 deg, +60 deg], continents outside. First evaluate a purely zonal temperature baseline,
    // then apply a cool ocean (-10 K) vs warm continent (+10 K) thermal contrast to isolate Matsuno-Gill deflection.
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double longitudeDegrees = computeEastLongitudeDegrees(direction);
        const double absoluteSineLatitude = std::abs(direction.coordinateY);
        const double zonalTemperature = 300.0 - 45.0 * absoluteSineLatitude * absoluteSineLatitude;
        columns.surfaceTemperatureKelvin[cellIndex] = zonalTemperature;
        if (std::abs(longitudeDegrees) <= 60.0) {
            columns.elevationMeters[cellIndex] = -4000.0;
            columns.waterMassKilograms[cellIndex] = 4000.0 * grid.cellAreasSquareMeters[cellIndex] * waterDensity;
        } else {
            columns.elevationMeters[cellIndex] = 300.0;
            columns.waterMassKilograms[cellIndex] = 0.0;
        }
    }

    const double elapsedSeconds = static_cast<double>(chronology::planetGenerationEnd.epochSeconds);
    const auto zonalControlWind = evaluateTwoDimensionalSurfaceWind(columns, elapsedSeconds, nullptr, true);

    auto contrastColumns = columns;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double longitudeDegrees = computeEastLongitudeDegrees(grid.cellDirections[cellIndex]);
        contrastColumns.surfaceTemperatureKelvin[cellIndex] += (std::abs(longitudeDegrees) <= 60.0) ? -10.0 : 10.0;
    }

    core::WorkQueue workQueue(4U);
    const auto windSingle = evaluateTwoDimensionalSurfaceWind(contrastColumns, elapsedSeconds, nullptr, true);
    const auto windMulti = evaluateTwoDimensionalSurfaceWind(contrastColumns, elapsedSeconds, &workQueue, true);

    double northernWestCoastMeridionalSum = 0.0;
    std::uint32_t northernWestCoastCount = 0U;
    double northernEastCoastMeridionalSum = 0.0;
    std::uint32_t northernEastCoastCount = 0U;
    double southernWestCoastMeridionalSum = 0.0;
    std::uint32_t southernWestCoastCount = 0U;
    double southernEastCoastMeridionalSum = 0.0;
    std::uint32_t southernEastCoastCount = 0U;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double latitudeDegrees = computeLatitudeDegrees(grid.cellDirections[cellIndex]);
        const double longitudeDegrees = computeEastLongitudeDegrees(grid.cellDirections[cellIndex]);
        const double deltaNorth =
            windSingle.windNorthMetersPerSecond[cellIndex] - zonalControlWind.windNorthMetersPerSecond[cellIndex];
        if (latitudeDegrees > 18.0 && latitudeDegrees < 42.0) {
            if (longitudeDegrees > 35.0 && longitudeDegrees < 65.0) {
                northernWestCoastMeridionalSum += deltaNorth;
                ++northernWestCoastCount;
            } else if (longitudeDegrees < -35.0 && longitudeDegrees > -65.0) {
                northernEastCoastMeridionalSum += deltaNorth;
                ++northernEastCoastCount;
            }
        } else if (latitudeDegrees < -18.0 && latitudeDegrees > -42.0) {
            if (longitudeDegrees > 35.0 && longitudeDegrees < 65.0) {
                southernWestCoastMeridionalSum += deltaNorth;
                ++southernWestCoastCount;
            } else if (longitudeDegrees < -35.0 && longitudeDegrees > -65.0) {
                southernEastCoastMeridionalSum += deltaNorth;
                ++southernEastCoastCount;
            }
        }
    }
    const double northernWestCoastMeanDeltaNorth =
        northernWestCoastCount > 0U ? northernWestCoastMeridionalSum / static_cast<double>(northernWestCoastCount)
                                    : 0.0;
    const double northernEastCoastMeanDeltaNorth =
        northernEastCoastCount > 0U ? northernEastCoastMeridionalSum / static_cast<double>(northernEastCoastCount)
                                    : 0.0;
    const double southernWestCoastMeanDeltaNorth =
        southernWestCoastCount > 0U ? southernWestCoastMeridionalSum / static_cast<double>(southernWestCoastCount)
                                    : 0.0;
    const double southernEastCoastMeanDeltaNorth =
        southernEastCoastCount > 0U ? southernEastCoastMeridionalSum / static_cast<double>(southernEastCoastCount)
                                    : 0.0;

    // Cross-ridge mechanical orographic blocking on a steep meridional mountain range in mid-latitude westerlies.
    auto mountainColumns = columns;
    std::vector<std::uint32_t> ridgeSlopeCells;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double latitudeDegrees = computeLatitudeDegrees(grid.cellDirections[cellIndex]);
        const double longitudeDegrees = computeEastLongitudeDegrees(grid.cellDirections[cellIndex]);
        if (std::abs(longitudeDegrees) > 60.0 && latitudeDegrees > 35.0 && latitudeDegrees < 58.0) {
            const double ridgeOffsetDegrees = std::abs(longitudeDegrees - 120.0);
            if (ridgeOffsetDegrees < 18.0) {
                mountainColumns.elevationMeters[cellIndex] =
                    300.0 + 25'000.0 * std::exp(-0.5 * (ridgeOffsetDegrees / 4.0) * (ridgeOffsetDegrees / 4.0));
            }
            if (ridgeOffsetDegrees > 3.0 && ridgeOffsetDegrees < 10.0) {
                ridgeSlopeCells.push_back(cellIndex);
            }
        }
    }
    const auto mountainWind = evaluateTwoDimensionalSurfaceWind(mountainColumns, elapsedSeconds, nullptr, false);
    double flatEastSpeedSum = 0.0;
    double blockedEastSpeedSum = 0.0;
    for (std::uint32_t cellIndex : ridgeSlopeCells) {
        flatEastSpeedSum += std::abs(zonalControlWind.windEastMetersPerSecond[cellIndex]);
        blockedEastSpeedSum += std::abs(mountainWind.windEastMetersPerSecond[cellIndex]);
    }
    const double blockingRatio = flatEastSpeedSum > 0.0 ? (blockedEastSpeedSum / flatEastSpeedSum) : 1.0;

    // Realistic 3 km meridional mountain range with matching lapse cooling: verifies resolution-independent
    // dimensionless mountain-height blocking (blockingRatio < 0.65), streamfunction ridge deflection, exact
    // divergence-free Q_atm (< 1e-14), and bitwise 1T == 4T parity.
    auto realisticMountainColumns = columns;
    const double wetLapseRate = evaluateAtmosphericEnvironmentalLapseRateKelvinPerMeter(
        realisticMountainColumns.parameters.surfaceGravityMetersPerSecondSquared,
        computeAtmosphericMixtureSpecificHeatJoulesPerKilogramKelvin(realisticMountainColumns.atmosphere),
        realisticMountainColumns.atmosphere.surfacePressurePascals, 0.35);
    std::vector<std::uint32_t> realisticRidgeSlopeCells;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double latitudeDegrees = computeLatitudeDegrees(grid.cellDirections[cellIndex]);
        const double longitudeDegrees = computeEastLongitudeDegrees(grid.cellDirections[cellIndex]);
        if (std::abs(longitudeDegrees) > 60.0 && latitudeDegrees > 35.0 && latitudeDegrees < 58.0) {
            const double ridgeOffsetDegrees = std::abs(longitudeDegrees - 120.0);
            if (ridgeOffsetDegrees < 18.0) {
                const double mountainElevation =
                    300.0 + 3000.0 * std::exp(-0.5 * (ridgeOffsetDegrees / 4.5) * (ridgeOffsetDegrees / 4.5));
                realisticMountainColumns.elevationMeters[cellIndex] = mountainElevation;
                const double baseTemperature = columns.surfaceTemperatureKelvin[cellIndex];
                realisticMountainColumns.surfaceTemperatureKelvin[cellIndex] =
                    baseTemperature -
                    evaluateElevationLapseCoolingKelvin(realisticMountainColumns.atmosphere.greenhouseBlanketingFactor,
                                                        mountainElevation - 300.0, wetLapseRate, baseTemperature);
            }
            if (ridgeOffsetDegrees > 3.0 && ridgeOffsetDegrees < 10.0) {
                realisticRidgeSlopeCells.push_back(cellIndex);
            }
        }
    }
    const auto realisticMountainWindSingle =
        evaluateTwoDimensionalSurfaceWind(realisticMountainColumns, elapsedSeconds, nullptr, true);
    const auto realisticMountainWindMulti =
        evaluateTwoDimensionalSurfaceWind(realisticMountainColumns, elapsedSeconds, &workQueue, true);
    double realisticFlatEastSpeedSum = 0.0;
    double realisticBlockedEastSpeedSum = 0.0;
    for (std::uint32_t cellIndex : realisticRidgeSlopeCells) {
        realisticFlatEastSpeedSum += std::abs(zonalControlWind.windEastMetersPerSecond[cellIndex]);
        realisticBlockedEastSpeedSum += std::abs(realisticMountainWindSingle.windEastMetersPerSecond[cellIndex]);
    }
    const double realisticBlockingRatio =
        realisticFlatEastSpeedSum > 0.0 ? (realisticBlockedEastSpeedSum / realisticFlatEastSpeedSum) : 1.0;
    const double realisticMountainAtmosphericDivergence =
        computeMaximumRelativeFluxDivergence(grid, realisticMountainWindSingle.atmosphericEdgeFluxCubicMetersPerSecond);
    double maximumStreamfunctionDeflection = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (realisticMountainColumns.elevationMeters[cellIndex] > 1500.0) {
            maximumStreamfunctionDeflection = std::max(
                maximumStreamfunctionDeflection,
                std::abs(realisticMountainWindSingle.atmosphericStreamfunctionSquareMetersPerSecond[cellIndex] -
                         zonalControlWind.atmosphericStreamfunctionSquareMetersPerSecond[cellIndex]));
        }
    }
    const bool realisticMountainParity =
        realisticMountainWindSingle.windEastMetersPerSecond == realisticMountainWindMulti.windEastMetersPerSecond &&
        realisticMountainWindSingle.windNorthMetersPerSecond == realisticMountainWindMulti.windNorthMetersPerSecond &&
        realisticMountainWindSingle.atmosphericStreamfunctionSquareMetersPerSecond ==
            realisticMountainWindMulti.atmosphericStreamfunctionSquareMetersPerSecond &&
        realisticMountainWindSingle.atmosphericEdgeFluxCubicMetersPerSecond ==
            realisticMountainWindMulti.atmosphericEdgeFluxCubicMetersPerSecond;

    const double relativeAtmosphericDivergence =
        computeMaximumRelativeFluxDivergence(grid, windSingle.atmosphericEdgeFluxCubicMetersPerSecond);
    const bool bitwiseParity =
        windSingle.windEastMetersPerSecond == windMulti.windEastMetersPerSecond &&
        windSingle.windNorthMetersPerSecond == windMulti.windNorthMetersPerSecond &&
        windSingle.windSpeedTenMetersPerSecond == windMulti.windSpeedTenMetersPerSecond &&
        windSingle.seaLevelReducedTemperatureKelvin == windMulti.seaLevelReducedTemperatureKelvin &&
        windSingle.atmosphericStreamfunctionSquareMetersPerSecond ==
            windMulti.atmosphericStreamfunctionSquareMetersPerSecond &&
        windSingle.atmosphericEdgeFluxCubicMetersPerSecond == windMulti.atmosphericEdgeFluxCubicMetersPerSecond;

    if (currentTest.verbose) {
        std::printf("  [columnClimate-wind] NH_westCoast_dvN=%.2f NH_eastCoast_dvN=%.2f SH_westCoast_dvN=%.2f "
                    "SH_eastCoast_dvN=%.2f ridgeRatio=%.3f realistic3kmRatio=%.3f mtnAtmDiv=%.3e atmDiv=%.3e\n",
                    northernWestCoastMeanDeltaNorth, northernEastCoastMeanDeltaNorth, southernWestCoastMeanDeltaNorth,
                    southernEastCoastMeanDeltaNorth, blockingRatio, realisticBlockingRatio,
                    realisticMountainAtmosphericDivergence, relativeAtmosphericDivergence);
    }

    requireSimulationCondition(
        failures,
        bitwiseParity && realisticMountainParity && northernWestCoastCount >= 4U && northernEastCoastCount >= 4U &&
            southernWestCoastCount >= 4U && southernEastCoastCount >= 4U && northernWestCoastMeanDeltaNorth < -1.0 &&
            northernEastCoastMeanDeltaNorth > 1.0 && southernWestCoastMeanDeltaNorth > 1.0 &&
            southernEastCoastMeanDeltaNorth < -1.0 && !ridgeSlopeCells.empty() && blockingRatio < 0.70 &&
            !realisticRidgeSlopeCells.empty() && realisticBlockingRatio < 0.65 &&
            maximumStreamfunctionDeflection > 1.0 && realisticMountainAtmosphericDivergence < 1.0e-14 &&
            relativeAtmosphericDivergence < 1.0e-14,
        "2D Matsuno-Gill wind drives clockwise NH / counter-clockwise SH anticyclones (equatorward continental west "
        "coast & poleward east coast), blocks cross-ridge flow on both 25 km and realistic 3 km mountain ranges "
        "(< 0.65) with streamfunction ridge deflection, produces exact divergence-free Q_atm (< 1e-14), and preserves "
        "1T == 4T bitwise parity");
}

void checkStommelOceanGyresAndEkmanUpwelling(int& failures) {
    auto built = buildTemperateEarthTestPlanet(3U);
    requireSimulationCondition(failures, built.has_value(), "Stommel ocean test planet initializes");
    if (!built) {
        return;
    }
    auto columns = std::move(*built);
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;

    // Meridional ocean basin spanning longitude [-55 deg, +55 deg] (110 deg wide, 4,000 m deep) flanked by continents,
    // with cool subtropical oceans (-10 K) and warm continents (+10 K) driving Matsuno-Gill eastern-boundary winds.
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double longitudeDegrees = computeEastLongitudeDegrees(direction);
        const double absoluteSineLatitude = std::abs(direction.coordinateY);
        const double zonalTemperature = 298.0 - 38.0 * absoluteSineLatitude * absoluteSineLatitude;
        if (std::abs(longitudeDegrees) <= 55.0) {
            columns.elevationMeters[cellIndex] = -4000.0;
            columns.waterMassKilograms[cellIndex] = 4000.0 * grid.cellAreasSquareMeters[cellIndex] * waterDensity;
            columns.surfaceTemperatureKelvin[cellIndex] = zonalTemperature - 8.0;
        } else {
            columns.elevationMeters[cellIndex] = 400.0;
            columns.waterMassKilograms[cellIndex] = 0.0;
            columns.surfaceTemperatureKelvin[cellIndex] = zonalTemperature + 8.0;
        }
    }

    const double elapsedSeconds = static_cast<double>(chronology::planetGenerationEnd.epochSeconds);
    core::WorkQueue workQueue(4U);
    const auto windField = evaluateTwoDimensionalSurfaceWind(columns, elapsedSeconds, &workQueue, false);
    const auto oceanSingle = evaluatePlanetaryOceanCirculation(columns, windField, nullptr);
    const auto oceanMulti = evaluatePlanetaryOceanCirculation(columns, windField, &workQueue);

    double northernSubtropicalStreamfunctionSum = 0.0;
    std::uint32_t northernSubtropicalCount = 0U;
    double southernSubtropicalStreamfunctionSum = 0.0;
    std::uint32_t southernSubtropicalCount = 0U;

    double northernPeakWesternNorthVelocity = 0.0;
    double southernPeakWesternSouthVelocity = 0.0;
    double interiorSpeedSum = 0.0;
    std::uint32_t interiorCellCount = 0U;

    double northernEasternBoundaryUpwellingSum = 0.0;
    std::uint32_t northernEasternBoundaryCount = 0U;
    double southernEasternBoundaryUpwellingSum = 0.0;
    std::uint32_t southernEasternBoundaryCount = 0U;

    double signedUpwellingAreaSum = 0.0;
    double absoluteUpwellingAreaSum = 0.0;
    double signedHeatAreaSum = 0.0;
    double absoluteHeatAreaSum = 0.0;

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (oceanSingle.activeOceanMask[cellIndex] == 0U) {
            continue;
        }
        const double area = grid.cellAreasSquareMeters[cellIndex];
        const double latitudeDegrees = computeLatitudeDegrees(grid.cellDirections[cellIndex]);
        const double longitudeDegrees = computeEastLongitudeDegrees(grid.cellDirections[cellIndex]);
        const double streamfunction = oceanSingle.barotropicStreamfunctionCubicMetersPerSecond[cellIndex];
        const double velocityEast = oceanSingle.oceanVelocityEastMetersPerSecond[cellIndex];
        const double velocityNorth = oceanSingle.oceanVelocityNorthMetersPerSecond[cellIndex];
        const double speed = std::hypot(velocityEast, velocityNorth);
        const double upwelling = oceanSingle.ekmanUpwellingVelocityMetersPerSecond[cellIndex];
        const double heatConvergence = oceanSingle.oceanHeatConvergenceWattsPerSquareMeter[cellIndex];

        signedUpwellingAreaSum += area * upwelling;
        absoluteUpwellingAreaSum += area * std::abs(upwelling);
        signedHeatAreaSum += area * heatConvergence;
        absoluteHeatAreaSum += area * std::abs(heatConvergence);

        if (latitudeDegrees > 15.0 && latitudeDegrees < 45.0) {
            northernSubtropicalStreamfunctionSum += streamfunction;
            ++northernSubtropicalCount;
            if (longitudeDegrees < -32.0) {
                northernPeakWesternNorthVelocity = std::max(northernPeakWesternNorthVelocity, velocityNorth);
            } else if (longitudeDegrees > -10.0 && longitudeDegrees < 35.0) {
                interiorSpeedSum += speed;
                ++interiorCellCount;
            }
            if (longitudeDegrees > 32.0 && latitudeDegrees < 38.0 &&
                isEasternOceanBoundaryCell(grid, oceanSingle.activeOceanMask, cellIndex, longitudeDegrees)) {
                northernEasternBoundaryUpwellingSum += upwelling;
                ++northernEasternBoundaryCount;
            }
        } else if (latitudeDegrees < -15.0 && latitudeDegrees > -45.0) {
            southernSubtropicalStreamfunctionSum += streamfunction;
            ++southernSubtropicalCount;
            if (longitudeDegrees < -32.0) {
                southernPeakWesternSouthVelocity = std::max(southernPeakWesternSouthVelocity, -velocityNorth);
            } else if (longitudeDegrees > -10.0 && longitudeDegrees < 35.0) {
                interiorSpeedSum += speed;
                ++interiorCellCount;
            }
            if (longitudeDegrees > 32.0 && latitudeDegrees > -38.0 &&
                isEasternOceanBoundaryCell(grid, oceanSingle.activeOceanMask, cellIndex, longitudeDegrees)) {
                southernEasternBoundaryUpwellingSum += upwelling;
                ++southernEasternBoundaryCount;
            }
        }
    }

    const double meanInteriorSpeed =
        interiorCellCount > 0U ? (interiorSpeedSum / static_cast<double>(interiorCellCount)) : 0.0;
    const double westernIntensificationRatio =
        meanInteriorSpeed > 0.0
            ? (std::min(northernPeakWesternNorthVelocity, southernPeakWesternSouthVelocity) / meanInteriorSpeed)
            : 0.0;
    const double northernMeanStreamfunctionSverdrups =
        northernSubtropicalCount > 0U
            ? (northernSubtropicalStreamfunctionSum / static_cast<double>(northernSubtropicalCount)) /
                  sverdrupVolumeTransportCubicMetersPerSecond
            : 0.0;
    const double southernMeanStreamfunctionSverdrups =
        southernSubtropicalCount > 0U
            ? (southernSubtropicalStreamfunctionSum / static_cast<double>(southernSubtropicalCount)) /
                  sverdrupVolumeTransportCubicMetersPerSecond
            : 0.0;
    const double northernEasternUpwelling =
        northernEasternBoundaryCount > 0U
            ? (northernEasternBoundaryUpwellingSum / static_cast<double>(northernEasternBoundaryCount))
            : 0.0;
    const double southernEasternUpwelling =
        southernEasternBoundaryCount > 0U
            ? (southernEasternBoundaryUpwellingSum / static_cast<double>(southernEasternBoundaryCount))
            : 0.0;

    const double relativeOceanDivergence =
        computeMaximumRelativeFluxDivergence(grid, oceanSingle.edgeVolumeFluxCubicMetersPerSecond);
    bool allCoastlineFluxesExactZero = true;
    for (std::size_t edgeIndex = 0U; edgeIndex < grid.edges.size(); ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        if (oceanSingle.activeOceanMask[edge.firstCellIndex] == 0U ||
            oceanSingle.activeOceanMask[edge.secondCellIndex] == 0U) {
            if (oceanSingle.edgeVolumeFluxCubicMetersPerSecond[edgeIndex] != 0.0) {
                allCoastlineFluxesExactZero = false;
            }
        }
    }

    const double relativeUpwellingResidual =
        absoluteUpwellingAreaSum > 0.0 ? (std::abs(signedUpwellingAreaSum) / absoluteUpwellingAreaSum) : 1.0;
    const double relativeHeatResidual =
        absoluteHeatAreaSum > 0.0 ? (std::abs(signedHeatAreaSum) / absoluteHeatAreaSum) : 1.0;

    const bool bitwiseParity =
        oceanSingle.hasActiveOceanCirculation && oceanMulti.hasActiveOceanCirculation &&
        oceanSingle.activeOceanMask == oceanMulti.activeOceanMask &&
        oceanSingle.barotropicStreamfunctionCubicMetersPerSecond ==
            oceanMulti.barotropicStreamfunctionCubicMetersPerSecond &&
        oceanSingle.edgeVolumeFluxCubicMetersPerSecond == oceanMulti.edgeVolumeFluxCubicMetersPerSecond &&
        oceanSingle.oceanVelocityEastMetersPerSecond == oceanMulti.oceanVelocityEastMetersPerSecond &&
        oceanSingle.oceanVelocityNorthMetersPerSecond == oceanMulti.oceanVelocityNorthMetersPerSecond &&
        oceanSingle.ekmanUpwellingVelocityMetersPerSecond == oceanMulti.ekmanUpwellingVelocityMetersPerSecond &&
        oceanSingle.oceanHeatConvergenceWattsPerSquareMeter == oceanMulti.oceanHeatConvergenceWattsPerSquareMeter &&
        oceanSingle.peakGyreTransportSverdrups == oceanMulti.peakGyreTransportSverdrups;

    // Dry planet fast-path control: must skip solver cleanly with hasActiveOceanCirculation == false.
    auto dryColumns = columns;
    std::fill(dryColumns.waterMassKilograms.begin(), dryColumns.waterMassKilograms.end(), 0.0);
    const auto dryOcean = evaluatePlanetaryOceanCirculation(dryColumns, windField, nullptr);

    // Controlled coastal Ekman upwelling test: pure equatorward wind along the eastern ocean boundary (continental
    // west coast) must produce strictly positive coastal upwelling (w_Ek > 0) in BOTH NH and SH with exact zero sum.
    TwoDimensionalSurfaceWindField equatorwardWind = windField;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double hemisphereSign = grid.cellDirections[cellIndex].coordinateY >= 0.0 ? 1.0 : -1.0;
        equatorwardWind.windEastMetersPerSecond[cellIndex] = 0.0;
        equatorwardWind.windNorthMetersPerSecond[cellIndex] = -8.0 * hemisphereSign;
        equatorwardWind.windSpeedTenMetersPerSecond[cellIndex] = 8.0;
    }
    const auto equatorwardOcean = evaluatePlanetaryOceanCirculation(columns, equatorwardWind, &workQueue);
    double controlledNorthernCoastalUpwellingSum = 0.0;
    std::uint32_t controlledNorthernCoastalCount = 0U;
    double controlledSouthernCoastalUpwellingSum = 0.0;
    std::uint32_t controlledSouthernCoastalCount = 0U;
    double controlledSignedUpwellingAreaSum = 0.0;
    double controlledAbsoluteUpwellingAreaSum = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (equatorwardOcean.activeOceanMask[cellIndex] == 0U) {
            continue;
        }
        const double area = grid.cellAreasSquareMeters[cellIndex];
        const double upwelling = equatorwardOcean.ekmanUpwellingVelocityMetersPerSecond[cellIndex];
        controlledSignedUpwellingAreaSum += area * upwelling;
        controlledAbsoluteUpwellingAreaSum += area * std::abs(upwelling);
        const double latitudeDegrees = computeLatitudeDegrees(grid.cellDirections[cellIndex]);
        const double longitudeDegrees = computeEastLongitudeDegrees(grid.cellDirections[cellIndex]);
        if (longitudeDegrees <= 32.0 ||
            !isEasternOceanBoundaryCell(grid, equatorwardOcean.activeOceanMask, cellIndex, longitudeDegrees)) {
            continue;
        }
        if (latitudeDegrees > 15.0 && latitudeDegrees < 42.0) {
            controlledNorthernCoastalUpwellingSum += upwelling;
            ++controlledNorthernCoastalCount;
        } else if (latitudeDegrees < -15.0 && latitudeDegrees > -42.0) {
            controlledSouthernCoastalUpwellingSum += upwelling;
            ++controlledSouthernCoastalCount;
        }
    }
    const double controlledNorthernUpwelling =
        controlledNorthernCoastalCount > 0U
            ? (controlledNorthernCoastalUpwellingSum / static_cast<double>(controlledNorthernCoastalCount))
            : 0.0;
    const double controlledSouthernUpwelling =
        controlledSouthernCoastalCount > 0U
            ? (controlledSouthernCoastalUpwellingSum / static_cast<double>(controlledSouthernCoastalCount))
            : 0.0;
    const double controlledUpwellingResidual =
        controlledAbsoluteUpwellingAreaSum > 0.0
            ? (std::abs(controlledSignedUpwellingAreaSum) / controlledAbsoluteUpwellingAreaSum)
            : 1.0;

    // Also verify Matsuno-Gill land-sea thermal contrast increases eastern-boundary coastal upwelling relative to a
    // purely zonal wind baseline on the same ocean basin.
    auto zonalColumns = columns;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double absoluteSineLatitude = std::abs(grid.cellDirections[cellIndex].coordinateY);
        zonalColumns.surfaceTemperatureKelvin[cellIndex] = 298.0 - 38.0 * absoluteSineLatitude * absoluteSineLatitude;
    }
    const auto zonalWind = evaluateTwoDimensionalSurfaceWind(zonalColumns, elapsedSeconds, &workQueue, false);
    const auto zonalOcean = evaluatePlanetaryOceanCirculation(zonalColumns, zonalWind, &workQueue);
    double zonalNorthernEasternUpwellingSum = 0.0;
    double zonalSouthernEasternUpwellingSum = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (oceanSingle.activeOceanMask[cellIndex] == 0U) {
            continue;
        }
        const double latitudeDegrees = computeLatitudeDegrees(grid.cellDirections[cellIndex]);
        const double longitudeDegrees = computeEastLongitudeDegrees(grid.cellDirections[cellIndex]);
        if (longitudeDegrees <= 32.0 ||
            !isEasternOceanBoundaryCell(grid, oceanSingle.activeOceanMask, cellIndex, longitudeDegrees)) {
            continue;
        }
        if (latitudeDegrees > 15.0 && latitudeDegrees < 38.0) {
            zonalNorthernEasternUpwellingSum += zonalOcean.ekmanUpwellingVelocityMetersPerSecond[cellIndex];
        } else if (latitudeDegrees < -15.0 && latitudeDegrees > -38.0) {
            zonalSouthernEasternUpwellingSum += zonalOcean.ekmanUpwellingVelocityMetersPerSecond[cellIndex];
        }
    }
    const double zonalNorthernEasternUpwelling =
        northernEasternBoundaryCount > 0U
            ? (zonalNorthernEasternUpwellingSum / static_cast<double>(northernEasternBoundaryCount))
            : 0.0;
    const double zonalSouthernEasternUpwelling =
        southernEasternBoundaryCount > 0U
            ? (zonalSouthernEasternUpwellingSum / static_cast<double>(southernEasternBoundaryCount))
            : 0.0;

    if (currentTest.verbose) {
        std::printf("  [columnClimate-ocean] peakSv=%.2f NH_psiMean=%.2fSv SH_psiMean=%.2fSv WBC_NH=%.3f "
                    "WBC_SH=%.3f interior=%.3f ratio=%.2fx ocDiv=%.3e ekRes=%.3e heatRes=%.3e "
                    "ctrlUpwellNH=%.3e ctrlUpwellSH=%.3e ctrlEkRes=%.3e mgDeltaNH=%.3e mgDeltaSH=%.3e\n",
                    oceanSingle.peakGyreTransportSverdrups, northernMeanStreamfunctionSverdrups,
                    southernMeanStreamfunctionSverdrups, northernPeakWesternNorthVelocity,
                    southernPeakWesternSouthVelocity, meanInteriorSpeed, westernIntensificationRatio,
                    relativeOceanDivergence, relativeUpwellingResidual, relativeHeatResidual,
                    controlledNorthernUpwelling, controlledSouthernUpwelling, controlledUpwellingResidual,
                    northernEasternUpwelling - zonalNorthernEasternUpwelling,
                    southernEasternUpwelling - zonalSouthernEasternUpwelling);
    }

    requireSimulationCondition(
        failures,
        bitwiseParity && !dryOcean.hasActiveOceanCirculation && northernMeanStreamfunctionSverdrups > 5.0 &&
            southernMeanStreamfunctionSverdrups < -5.0 && oceanSingle.peakGyreTransportSverdrups >= 15.0 &&
            oceanSingle.peakGyreTransportSverdrups <= 60.0 && westernIntensificationRatio > 3.0 &&
            northernPeakWesternNorthVelocity > 0.015 && southernPeakWesternSouthVelocity > 0.015 &&
            relativeOceanDivergence < 1.0e-14 && allCoastlineFluxesExactZero && relativeUpwellingResidual < 1.0e-14 &&
            relativeHeatResidual < 1.0e-13 && controlledNorthernCoastalCount >= 2U &&
            controlledSouthernCoastalCount >= 2U && controlledNorthernUpwelling > 1.0e-7 &&
            controlledSouthernUpwelling > 1.0e-7 && controlledUpwellingResidual < 1.0e-14 &&
            northernEasternUpwelling > zonalNorthernEasternUpwelling &&
            southernEasternUpwelling > zonalSouthernEasternUpwelling,
        "Spherical Stommel-Ekman ocean gyres produce NH clockwise (psi > 0) & SH counter-clockwise (psi < 0) "
        "poleward western boundary currents (> 3x interior, 15-60 Sv), exact divergence-free Q_oc (< 1e-14) with 0.0 "
        "on coastlines, exact zero-sum Ekman upwelling (< 1e-14) with positive subtropical eastern-boundary upwelling "
        "in both hemispheres, and 1T == 4T bitwise parity");
}

} // namespace

int runColumnClimateCoreTests() {
    int failures = 0;
    checkSparseSolverAndLapseLaws(failures);
    columnClimateMultigridDetail::verifyColumnClimateMultigrid(failures);
    checkTwoDimensionalMatsunoGillSurfaceWind(failures);
    checkStommelOceanGyresAndEkmanUpwelling(failures);
    columnClimateHeatDetail::verifyColumnClimateHeat(failures);
    verifyColumnClimateMoisture(failures);
    columnClimateCacheDetail::verifyStepClimateTransferCacheInvalidation(failures);
    return failures;
}

} // namespace derivean::simulation::test
