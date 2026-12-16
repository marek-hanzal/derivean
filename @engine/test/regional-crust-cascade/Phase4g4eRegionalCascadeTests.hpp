#pragma once
// Cohesive Phase 4G-4e verification suite (~560 lines): keeps the three coupled regional-cascade regression checks
// (two-layer cohesive cliff & monotone bicubic, thermo-viscous solidification levees & live flow, Stage C outcrop &
// hot Step 2 magma-ocean performance gate) together for RegionalCrustCascadeTests.cpp.

#include "crustal-impacts/fn/BuildImpactCraterSpatialIndex.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/EvaluateRegionalCrustCascade.hpp"
#include "regional-crust-cascade/fn/EvaluateStageCOutcropMicroRelief.hpp"
#include "regional-crust-cascade/fn/RegionalCubeSphereAddressing.hpp"
#include "regional-crust-cascade/fn/SampleRegionalCrustTile.hpp"
#include "regional-crust-cascade/fn/SolveStageAMacroTile.hpp"
#include "regional-crust-cascade/fn/SolveStageBMicroTile.hpp"
#include "regional-crust-cascade/fn/SolveStageCOutcropTile.hpp"
#include "regional-crust-cascade/fn/StepConservativeDryHillslope.hpp"
#include "regional-crust-cascade/fn/StepConservativeGravityCurrent.hpp"
#include "regional-crust-cascade/service/RegionalCrustCascadeCache.hpp"
#include "surface-flow-patch/fn/BuildLocalSurfaceFlowPatch.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluatePlanetaryCascadePoint.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-relief/fn/SampleAuthoritativeSurfaceElevation.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>
#include <numbers>
#include <thread>
#include <vector>

namespace derivean::engine::test {

// Verifies Pillar 1 (cohesive bedrock cliff >= 60 deg while loose granular relaxes <= 35.5 deg with < 1e-6 m drift)
// and Pillar 2 (Fritsch-Carlson monotone bicubic zero overshoot across steep cliff crests vs Catmull-Rom Gibbs
// ringing).
[[nodiscard]] inline bool checkPhase4g4eTwoLayerCliffAndMonotoneReconstruction() {
    using namespace derivean::engine::regionalCrustCascade;
    constexpr std::uint32_t side = 64U;
    constexpr std::size_t cellCount = static_cast<std::size_t>(side) * side;
    const std::vector<float> spacing(cellCount, 2.0f);
    const std::vector<float> area(cellCount, 4.0f);
    const std::vector<float> damage(cellCount, 0.05f);
    const std::vector<float> competence(cellCount, 0.90f);
    const std::vector<float> axisU(cellCount, 1.0f);
    const std::vector<float> axisV(cellCount, 0.0f);
    const std::vector<float> anisotropy(cellCount, 0.0f);
    std::vector<float> intactElevation(cellCount, 0.0f);
    std::vector<float> granularThickness(cellCount, 0.0f);
    std::vector<float> totalElevation(cellCount, 0.0f);
    std::vector<float> exhumation(cellCount, 0.0f);

    for (std::uint32_t row = 0U; row < side; ++row) {
        for (std::uint32_t column = 0U; column < side; ++column) {
            const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
            // Steep vertical cohesive intact bedrock cliff (45 m << H_c ~= 230 m) on the east half.
            if (column >= 40U) {
                intactElevation[cellIndex] = 45.0f;
            }
            // Steep cohesionless loose granular scree cone (~48 deg initial slope) on the flat west plain.
            const double radiusMeters =
                std::hypot(static_cast<double>(column) - 16.0, static_cast<double>(row) - 32.0) * 2.0;
            if (radiusMeters < 12.0) {
                granularThickness[cellIndex] = static_cast<float>(13.5 * (1.0 - radiusMeters / 12.0));
            }
            totalElevation[cellIndex] = intactElevation[cellIndex] + granularThickness[cellIndex];
        }
    }

    double initialVolume = 0.0;
    double totalArea = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        initialVolume += static_cast<double>(totalElevation[cellIndex]) * static_cast<double>(area[cellIndex]);
        totalArea += static_cast<double>(area[cellIndex]);
    }

    ConservativeHillslopeScratch scratch{};
    const ConservativeHillslopeParameters parameters{
        .sideCells = side,
        .baseDiffusivityStepSquareMeters = 1.6f,
        .granularReferenceThicknessMeters = 0.45f,
        .intactSlopeHeadroom = 1.50f,
        .jointAnisotropyStrength = 0.0f,
        .gravityMetersPerSecondSquared = 9.81f,
        .rockDensityKilogramsPerCubicMeter = static_cast<float>(referenceIntactRockDensityKilogramsPerCubicMeter),
        .referenceLaboratoryCohesionPascals = static_cast<float>(referenceIntactLaboratoryCohesionPascals),
        .zeroExteriorBoundaryFlux = true,
    };
    for (int step = 0; step < 32; ++step) {
        stepConservativeRoeringDryHillslope(parameters, spacing, spacing, area, damage, competence, axisU, axisV,
                                            anisotropy, intactElevation, granularThickness, totalElevation, exhumation,
                                            scratch, nullptr);
    }

    double finalVolume = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        finalVolume += static_cast<double>(totalElevation[cellIndex]) * static_cast<double>(area[cellIndex]);
    }
    const double meanElevationDriftMeters = std::abs(finalVolume - initialVolume) / totalArea;
    const std::size_t cliffFaceIndex = 32U * side + 39U;
    const double intactCliffSlope =
        std::abs(static_cast<double>(intactElevation[cliffFaceIndex + 1U] - intactElevation[cliffFaceIndex])) / 2.0;
    const double intactCliffDegrees = std::atan(intactCliffSlope) * (180.0 / std::numbers::pi);

    double maximumGranularSlopeDegrees = 0.0;
    for (std::uint32_t row = 8U; row < 56U; ++row) {
        for (std::uint32_t column = 4U; column < 30U; ++column) {
            const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
            const double slopeU = std::abs(totalElevation[cellIndex + 1U] - totalElevation[cellIndex]) / 2.0;
            const double slopeV = std::abs(totalElevation[cellIndex + side] - totalElevation[cellIndex]) / 2.0;
            maximumGranularSlopeDegrees = std::max(maximumGranularSlopeDegrees,
                                                   std::atan(std::hypot(slopeU, slopeV)) * (180.0 / std::numbers::pi));
        }
    }

    float maximumMonotoneOvershootMeters = 0.0f;
    float maximumCatmullRomOvershootMeters = 0.0f;
    for (int sampleIndex = 0; sampleIndex <= 100; ++sampleIndex) {
        const float fraction = static_cast<float>(sampleIndex) / 100.0f;
        const float monotoneValue = evaluateMonotoneCubicHermiteKernel(0.0f, 0.0f, 40.0f, 40.0f, fraction);
        maximumMonotoneOvershootMeters =
            std::max({maximumMonotoneOvershootMeters, monotoneValue - 40.0f, -monotoneValue});
        // Reference unconstrained Catmull-Rom kernel across the same cliff step [0, 0, 40, 40] -> [0, 40] + overshoot.
        const float fractionSquared = fraction * fraction;
        const float fractionCubed = fractionSquared * fraction;
        const float catmullValue = 0.5f * (40.0f * fraction + 80.0f * fractionSquared - 40.0f * fractionCubed);
        const float catmullCrestValue =
            0.5f * (80.0f + 40.0f * fraction - 80.0f * fractionSquared + 40.0f * fractionCubed);
        maximumCatmullRomOvershootMeters =
            std::max({maximumCatmullRomOvershootMeters, catmullValue - 40.0f, catmullCrestValue - 40.0f});
    }

    std::printf("  [4G-4e] two-layer-cliff intactCliff=%.1f deg granularCone=%.1f deg massDrift=%.2e m | "
                "monotoneOvershoot=%.6f m (catmull=%.2f m)\n",
                intactCliffDegrees, maximumGranularSlopeDegrees, meanElevationDriftMeters,
                maximumMonotoneOvershootMeters, maximumCatmullRomOvershootMeters);
    return intactCliffDegrees >= 60.0 && maximumGranularSlopeDegrees <= 35.5 && meanElevationDriftMeters < 1.0e-6 &&
           maximumMonotoneOvershootMeters == 0.0f && maximumCatmullRomOvershootMeters > 2.0f;
}

// Verifies Pillar 3: thermo-viscous radiative margin cooling creates dark quenched raised levees framing a molten core
// (>= 1,400 K) with exact total volume conservation, plus live SurfaceFlow activation on molten conduits vs cold rock.
[[nodiscard]] inline bool checkPhase4g4eThermoViscousLeveesAndLiveFlow(const planetRun::Snapshot& cooledSnapshot) {
    using namespace derivean::engine::regionalCrustCascade;
    constexpr std::uint32_t side = 48U;
    constexpr std::size_t cellCount = static_cast<std::size_t>(side) * side;
    const std::vector<float> spacing(cellCount, 16.0f);
    const std::vector<float> area(cellCount, 256.0f);
    const std::vector<float> density(cellCount, 2'950.0f);
    const std::vector<float> viscosity(cellCount, 120.0f);
    std::vector<float> intactElevation(cellCount, 0.0f);
    std::vector<float> fluidThickness(cellCount, 0.0f);
    std::vector<float> totalElevation(cellCount, 0.0f);
    std::vector<float> fluidTemperature(cellCount, 280.0f);
    std::vector<float> quenchedCrust(cellCount, 0.0f);

    for (std::uint32_t row = 0U; row < side; ++row) {
        for (std::uint32_t column = 0U; column < side; ++column) {
            const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
            const float distanceFromAxis = std::abs(static_cast<float>(column) - 24.0f);
            if (row >= 6U && row <= 42U) {
                if (distanceFromAxis <= 1.5f) {
                    fluidThickness[cellIndex] = 10.0f;
                    fluidTemperature[cellIndex] = 1'490.0f;
                } else if (distanceFromAxis <= 4.5f) {
                    fluidThickness[cellIndex] = 0.35f;
                    fluidTemperature[cellIndex] = 1'460.0f;
                }
            }
            totalElevation[cellIndex] = intactElevation[cellIndex] + fluidThickness[cellIndex];
        }
    }

    double initialVolume = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        initialVolume += static_cast<double>(totalElevation[cellIndex]) * static_cast<double>(area[cellIndex]);
    }
    ThermoViscousSolidificationState solidification{
        .ambientTemperatureKelvin = 280.0,
        .solidusTemperatureKelvin = 1'320.0,
        .liquidusTemperatureKelvin = 1'520.0,
        .thermalEmissivity = 0.92,
        .radiativeCoolingDurationSeconds = 1'800.0,
        .intactElevationMetersInOut = &intactElevation,
        .fluidTemperatureKelvinInOut = &fluidTemperature,
        .quenchedCrustFractionInOut = &quenchedCrust,
    };
    ConservativeHillslopeScratch scratch{};
    for (int step = 0; step < 6; ++step) {
        stepConservativeSurfaceFluidGravityCurrent(side, 9.81, 30.0, spacing, spacing, area, density, viscosity,
                                                   totalElevation, fluidThickness, scratch, nullptr, &solidification);
    }

    double finalVolume = 0.0;
    float peakMarginQuenchedCrust = 0.0f;
    float peakMarginSolidifiedBankMeters = 0.0f;
    float coreTemperatureKelvin = 0.0f;
    float coreRemainingFluidMeters = 0.0f;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        finalVolume += static_cast<double>(totalElevation[cellIndex]) * static_cast<double>(area[cellIndex]);
    }
    for (std::uint32_t column = 20U; column <= 28U; ++column) {
        const std::size_t cellIndex = 24U * side + column;
        if (column == 24U) {
            coreTemperatureKelvin = fluidTemperature[cellIndex];
            coreRemainingFluidMeters = fluidThickness[cellIndex];
        } else if (column <= 22U || column >= 26U) {
            peakMarginQuenchedCrust = std::max(peakMarginQuenchedCrust, quenchedCrust[cellIndex]);
            peakMarginSolidifiedBankMeters = std::max(peakMarginSolidifiedBankMeters, intactElevation[cellIndex]);
        }
    }
    const double relativeVolumeError = std::abs(finalVolume - initialVolume) / std::max(initialVolume, 1.0);

    // Live SurfaceFlow wiring check: active molten channel activates SurfaceFlow while cold rock remains inactive.
    bool liveFlowActiveOnMolten = false;
    bool liveFlowInactiveOnCold = false;
    float probedTileAMaxFluidMeters = 0.0f;
    double probedStageCMobileMeters = 0.0;
    double probedStageCSkinKelvin = 0.0;
    if (cooledSnapshot.crustalSurface && cooledSnapshot.sample && cooledSnapshot.sample->matter &&
        cooledSnapshot.sample->matter->grid) {
        const auto baseRelief = surfaceExplorer::prepareSurfaceRelief(cooledSnapshot);
        const auto& surfaceGrid = (baseRelief && baseRelief->planetaryCells && baseRelief->planetaryCells->grid)
                                      ? *baseRelief->planetaryCells->grid
                                      : *world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
                                            cooledSnapshot.crustalSurface->subdivisionLevel, 1.0);
        const std::uint32_t targetCell = cooledSnapshot.crustalSurface->cellCount / 4U;
        const auto& cellDirection = surfaceGrid.cellDirections[targetCell];
        const glm::dvec3 siteDirection =
            glm::normalize(glm::dvec3{cellDirection.coordinateX, cellDirection.coordinateY, cellDirection.coordinateZ});
        const auto clock = cooledSnapshot.sample->time.elapsedSeconds.toSimulationClock();

        auto makeTestSnapshot = [&](float heatFlux, float skinKelvin, float emplacedFluidMeters) {
            auto copy = std::make_shared<planetRun::Snapshot>(cooledSnapshot);
            auto crustal =
                std::make_shared<simulation::crustalSurface::CrustalSurfaceState>(*cooledSnapshot.crustalSurface);
            std::fill(crustal->surfaceFluidHeatFluxWattsPerSquareMeter.begin(),
                      crustal->surfaceFluidHeatFluxWattsPerSquareMeter.end(), 0.0f);
            std::fill(crustal->surfaceSkinTemperatureKelvin.begin(), crustal->surfaceSkinTemperatureKelvin.end(),
                      280.0f);
            std::fill(crustal->emplacedSurfaceFluidThicknessMeters.begin(),
                      crustal->emplacedSurfaceFluidThicknessMeters.end(), 0.0f);
            crustal->revision += heatFlux > 0.0f ? 101U : 102U;
            crustal->surfaceFluidHeatFluxWattsPerSquareMeter[targetCell] = heatFlux;
            crustal->surfaceSkinTemperatureKelvin[targetCell] = skinKelvin;
            crustal->emplacedSurfaceFluidThicknessMeters[targetCell] = emplacedFluidMeters;
            if (heatFlux > 0.0f) {
                const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[targetCell];
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    crustal->surfaceSkinTemperatureKelvin[surfaceGrid.cellNeighborIndices[targetCell][slot]] =
                        skinKelvin;
                }
            }
            copy->crustalSurface = crustal;
            auto continuation = cooledSnapshot.sample->continuation;
            continuation.crustalSurface = crustal;
            copy->sample =
                std::make_shared<const planetRun::PlanetSampleStore::Sample>(planetRun::PlanetSampleStore::Sample{
                    cooledSnapshot.sample->matter, cooledSnapshot.sample->time, std::move(continuation)});
            return copy;
        };
        const auto coldSnapshot = makeTestSnapshot(0.0f, 280.0f, 35.0f);
        const auto moltenSnapshot = makeTestSnapshot(40.0f, 1'850.0f, 450.0f);
        glm::dvec3 conduitSiteDirection = siteDirection;
        if (const auto moltenRelief = surfaceExplorer::prepareSurfaceRelief(*moltenSnapshot);
            moltenRelief && moltenRelief->planetaryCells) {
            const auto moltenSource = makeRegionalCrustSourceView(*moltenRelief->planetaryCells);
            const std::uint32_t stageAResolution = computeStageAGridResolution(moltenSource.planetRadiusMeters);
            const auto tileLocation =
                simulation::crustalImpacts::projectUnitDirectionToCubeSphereTile(cellDirection, stageAResolution);
            RegionalCrustCascadeCache probeCache{};
            const auto tileA = probeCache.acquireStageATile(moltenSource, tileLocation.faceIndex, tileLocation.tileX,
                                                            tileLocation.tileY);
            if (tileA && !tileA->emplacedFluidThicknessMeters.empty()) {
                float deepestMobileMeters = 0.0f;
                std::uint32_t hottestRow = regionalTileTotalSideCells / 2U;
                std::uint32_t hottestColumn = regionalTileTotalSideCells / 2U;
                for (std::uint32_t row = regionalTileHaloCells; row < regionalTileHaloCells + regionalTileCoreSideCells;
                     ++row) {
                    for (std::uint32_t column = regionalTileHaloCells;
                         column < regionalTileHaloCells + regionalTileCoreSideCells; ++column) {
                        const float candidateFluidMeters =
                            tileA->emplacedFluidThicknessMeters[static_cast<std::size_t>(row) *
                                                                    regionalTileTotalSideCells +
                                                                column];
                        if (candidateFluidMeters > deepestMobileMeters) {
                            deepestMobileMeters = candidateFluidMeters;
                            hottestRow = row;
                            hottestColumn = column;
                        }
                    }
                }
                probedTileAMaxFluidMeters = deepestMobileMeters;
                if (deepestMobileMeters > 0.05f) {
                    const double coordinateU =
                        computeTileCellCoordinate(tileLocation.tileX, stageAResolution, hottestColumn);
                    const double coordinateV =
                        computeTileCellCoordinate(tileLocation.tileY, stageAResolution, hottestRow);
                    const auto hotUnit = simulation::crustalImpacts::cubeSphereCoordinateToUnitDirection(
                        tileLocation.faceIndex, coordinateU, coordinateV);
                    conduitSiteDirection =
                        glm::normalize(glm::dvec3{hotUnit.coordinateX, hotUnit.coordinateY, hotUnit.coordinateZ});
                }
            }
        }
        {
            const auto probeSampler = surfaceExplorer::UnifiedAuthoritativeElevationSampler::create(*moltenSnapshot);
            std::uint32_t probeHint = std::numeric_limits<std::uint32_t>::max();
            glm::vec3 probeAlbedo{};
            surfaceExplorer::UnifiedAuthoritativeElevationSampler::CascadeMoltenFluidSample probeMelt{};
            static_cast<void>(probeSampler.sampleElevationMeters(conduitSiteDirection, probeHint,
                                                                 &probedStageCSkinKelvin, &probeAlbedo, &probeMelt));
            probedStageCMobileMeters = probeMelt.mobileDepthMeters;
        }
        surfaceFlowPatch::LocalSurfaceFlowPatch coldPatch{};
        surfaceFlowPatch::LocalSurfaceFlowPatch moltenPatch{};
        surfaceFlowPatch::initializeLocalSurfaceFlowPatch(coldPatch, *coldSnapshot, conduitSiteDirection, clock);
        surfaceFlowPatch::initializeLocalSurfaceFlowPatch(moltenPatch, *moltenSnapshot, conduitSiteDirection, clock);
        liveFlowInactiveOnCold = !coldPatch.hasActiveMobileFlow;
        liveFlowActiveOnMolten = moltenPatch.hasActiveMobileFlow;
    }

    std::printf("  [4G-4e] thermo-levees core(T=%.1f K fluid=%.2f m) margin(quenched=%.2f bank=%.2f m) volErr=%.2e | "
                "liveFlow(molten=%d coldInactive=%d tileAFluid=%.2f m stageCMelt=%.2f m skin=%.1f K)\n",
                coreTemperatureKelvin, coreRemainingFluidMeters, peakMarginQuenchedCrust,
                peakMarginSolidifiedBankMeters, relativeVolumeError, liveFlowActiveOnMolten ? 1 : 0,
                liveFlowInactiveOnCold ? 1 : 0, probedTileAMaxFluidMeters, probedStageCMobileMeters,
                probedStageCSkinKelvin);
    return coreTemperatureKelvin >= 1'400.0f && coreRemainingFluidMeters > 2.0f && peakMarginQuenchedCrust > 0.5f &&
           peakMarginSolidifiedBankMeters > 0.1f && relativeVolumeError < 1.0e-5 && liveFlowActiveOnMolten &&
           liveFlowInactiveOnCold;
}

// Verifies Pillars 4 & 5 + P0 hot early-planet performance gate:
// - Stage C (2.0 m/cell) seams < 1 mm, cold solve <= 35 ms, cache hit <= 100 ns, 1T==4T bitwise, B<->C smooth blend;
// - Aged dry bombarded plain shows cooling fractures + micro-craters + boulders while flat-sphere stays 0.000000000 m;
// - Hot early planet (Seed 42 Step 2 magma ocean): coldStageA <= 80 ms, coldStageB <= 60 ms, coldStageC <= 50 ms!
[[nodiscard]] inline bool checkPhase4g4eStageCOutcropAndHotEarlyPlanetBenchmark(
    const planetRun::Snapshot& evolvedSnapshot) {
    using namespace derivean::engine::regionalCrustCascade;
    using namespace derivean::engine::surfaceExplorer;

    // 1. Flat sphere Stage C remains identically 0.000000000 m.
    constexpr double radiusMeters = 6.371e6;
    const auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(4U, 1.0);
    if (!grid || grid->totalCellCount == 0U) {
        return false;
    }
    const std::size_t cellCount = grid->totalCellCount;
    const std::vector<double> zeroElevations(cellCount, 0.0);
    const std::vector<double> uniformTemperatures(cellCount, 260.0);
    const std::vector<glm::vec3> uniformAlbedos(cellCount, {0.10f, 0.10f, 0.10f});
    const std::vector<float> zeroDamages(cellCount, 0.0f);
    const std::vector<CellStratigraphySummary> emptyStratigraphy(cellCount);
    const auto flatPlanetary =
        buildPlanetarySurfaceRelief(grid, radiusMeters, zeroElevations, uniformTemperatures, uniformAlbedos, true,
                                    zeroElevations, zeroDamages, emptyStratigraphy, true, 71U);
    RegionalCrustCascadeCache flatCache{};
    const auto flatSource = makeRegionalCrustSourceView(flatPlanetary);
    const auto flatTileC = flatCache.acquireStageCTile(flatSource, 0U, 76U * 128U, 76U * 128U);
    const auto flatSampleC =
        sampleRegionalCascadeStage(flatCache, flatSource, {1.0, 0.0, 0.0}, RegionalCrustTileStage::StageCOutcrop);
    const bool flatStageCZero = flatTileC && flatTileC->isTriviallyFlat && flatSampleC.elevationMeters == 0.0;

    // 2. Aged dry bombarded basalt plain (0 m base, 280 K, fluence = 0.08 / km^2) -> genuine cooling fractures,
    //    micro-craters, and angular boulders with < 1 mm seams & 1T == 4T bitwise determinism!
    simulation::crustalSurface::CrustalSurfaceState agedCrustal{};
    agedCrustal.subdivisionLevel = 4U;
    agedCrustal.mantleSubdivisionLevel = 2U;
    agedCrustal.cellCount = grid->totalCellCount;
    agedCrustal.revision = 77U;
    agedCrustal.planetRadiusMeters = radiusMeters;
    agedCrustal.surfaceElevationMeters.assign(cellCount, 0.0f);
    agedCrustal.plateVelocityEastMetersPerSecond.assign(cellCount, 0.0f);
    agedCrustal.plateVelocityNorthMetersPerSecond.assign(cellCount, 0.0f);
    agedCrustal.plasticDamage.assign(cellCount, 0.25f);
    agedCrustal.strainRateInvariantPerSecond.assign(cellCount, 0.0f);
    agedCrustal.surfaceSkinTemperatureKelvin.assign(cellCount, 280.0f);
    agedCrustal.emplacedSurfaceFluidThicknessMeters.assign(cellCount, 0.0f);
    agedCrustal.surfaceFluidHeatFluxWattsPerSquareMeter.assign(cellCount, 0.0f);
    const std::uint8_t basaltKey = static_cast<std::uint8_t>(simulation::thermodynamics::basaltComponent);
    for (std::uint32_t layer = 0U; layer < simulation::crustalSurface::crustalStratigraphyLayerCount; ++layer) {
        agedCrustal.layerThicknessMeters[layer].assign(cellCount, 4'500.0f);
        agedCrustal.layerPrimarySpeciesKeys[layer].assign(cellCount, basaltKey);
        agedCrustal.layerSecondarySpeciesKeys[layer].assign(cellCount, 0U);
        agedCrustal.layerSecondaryFractionBytes[layer].assign(cellCount, 0U);
    }
    agedCrustal.impactCatalog.bombardmentSeed = 42'424'242ULL;
    agedCrustal.impactCatalog.referenceGravityMetersPerSecondSquared = 9.81;
    agedCrustal.impactCatalog.cellImpactFluencePerSquareKilometer.assign(cellCount, 0.08f);
    agedCrustal.impactCatalog.cellImpactDegradation.assign(cellCount, 0.05f);
    agedCrustal.impactCatalog.cellImpactBurialDepthMeters.assign(cellCount, 0.0f);
    agedCrustal.impactCatalog.cellImpactBurialFluenceCeiling.assign(cellCount, 0.0f);

    auto agedPlanetary =
        buildPlanetarySurfaceRelief(grid, radiusMeters, zeroElevations, uniformTemperatures, uniformAlbedos, true,
                                    zeroElevations, agedCrustal.plasticDamage, emptyStratigraphy, true, 77U);
    agedPlanetary.crustalSurface = std::make_shared<const simulation::crustalSurface::CrustalSurfaceState>(agedCrustal);
    agedPlanetary.impactCatalog =
        std::make_shared<const simulation::crustalImpacts::ImpactCraterCatalog>(agedCrustal.impactCatalog);
    agedPlanetary.impactSpatialIndex = std::make_shared<const simulation::crustalImpacts::ImpactCraterSpatialIndex>(
        simulation::crustalImpacts::buildImpactCraterSpatialIndex(*grid, radiusMeters, agedCrustal.impactCatalog));
    agedPlanetary.isUniformElevation = false;
    const auto agedSource = makeRegionalCrustSourceView(agedPlanetary);
    const std::uint32_t stageCResolution = computeStageCGridResolution(radiusMeters);
    const auto agedFaceC = simulation::crustalImpacts::projectUnitDirectionToCubeSphereTile(
        core::Vector3Double{1.0, 0.0, 0.0}, stageCResolution);
    RegionalCrustCascadeCache agedCache{};
    const auto agedParentB =
        agedCache.acquireStageBTile(agedSource, agedFaceC.faceIndex, agedFaceC.tileX / stageCSubdivisionsPerStageB,
                                    agedFaceC.tileY / stageCSubdivisionsPerStageB);
    const RegionalCrustTileKey agedKeyC{.sourceRunIdentity = agedSource.sourceRunIdentity,
                                        .sourceMatterRevision = agedSource.sourceMatterRevision,
                                        .sourceCrustalSurfaceRevision = agedSource.sourceCrustalSurfaceRevision,
                                        .faceIndex = agedFaceC.faceIndex,
                                        .stage = RegionalCrustTileStage::StageCOutcrop,
                                        .tileX = agedFaceC.tileX,
                                        .tileY = agedFaceC.tileY};
    core::WorkQueue workerQueue(4U);
    const auto agedTileC1T = solveStageCOutcropTile(agedSource, *agedParentB, agedKeyC, stageCResolution, nullptr);
    const auto startAgedC = std::chrono::steady_clock::now();
    const auto agedTileC4T = solveStageCOutcropTile(agedSource, *agedParentB, agedKeyC, stageCResolution, &workerQueue);
    const double agedColdCMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startAgedC).count();
    bool agedBitwiseIdentical = agedTileC1T.elevationMeters.size() == agedTileC4T.elevationMeters.size();
    for (std::size_t index = 0U; agedBitwiseIdentical && index < agedTileC1T.elevationMeters.size(); ++index) {
        agedBitwiseIdentical = std::bit_cast<std::uint32_t>(agedTileC1T.elevationMeters[index]) ==
                               std::bit_cast<std::uint32_t>(agedTileC4T.elevationMeters[index]);
    }
    double agedMinimumMeters = 1.0e9;
    double agedMaximumMeters = -1.0e9;
    double agedSubTwoMeterBoulderPeakMeters = 0.0;
    double agedSubTwoMeterPitDepthMeters = 0.0;
    for (int sampleRow = 0; sampleRow < 32; ++sampleRow) {
        for (int sampleColumn = 0; sampleColumn < 32; ++sampleColumn) {
            const double coordinateU =
                -1.0 + 2.0 * (static_cast<double>(agedFaceC.tileX) + (static_cast<double>(sampleColumn) + 0.5) / 32.0) /
                           static_cast<double>(stageCResolution);
            const double coordinateV =
                -1.0 + 2.0 * (static_cast<double>(agedFaceC.tileY) + (static_cast<double>(sampleRow) + 0.5) / 32.0) /
                           static_cast<double>(stageCResolution);
            const auto sample = sampleRegionalCrustTile(agedTileC4T, coordinateU, coordinateV);
            agedMinimumMeters = std::min(agedMinimumMeters, sample.elevationMeters);
            agedMaximumMeters = std::max(agedMaximumMeters, sample.elevationMeters);
            // Probe sub-2m outcrop detail over a 16 m x 16 m patch at 0.5 m spacing (boulders > 0 and pits < 0).
            const double subScaledU =
                static_cast<double>(agedFaceC.tileX) +
                (static_cast<double>(sampleColumn) * 0.25 + 8.0) / static_cast<double>(regionalTileCoreSideCells);
            const double subScaledV =
                static_cast<double>(agedFaceC.tileY) +
                (static_cast<double>(sampleRow) * 0.25 + 8.0) / static_cast<double>(regionalTileCoreSideCells);
            RegionalCrustTileSample microProbe{};
            microProbe.valid = true;
            microProbe.granularThicknessMeters = 0.35f;
            microProbe.rockDamage = 0.25f;
            applyStageCSubMeterOutcropDetail(agedTileC4T, subScaledU, subScaledV, microProbe);
            agedSubTwoMeterBoulderPeakMeters = std::max(agedSubTwoMeterBoulderPeakMeters, microProbe.elevationMeters);
            agedSubTwoMeterPitDepthMeters = std::min(agedSubTwoMeterPitDepthMeters, microProbe.elevationMeters);
        }
    }
    const double agedOutcropReliefMeters = agedMaximumMeters - agedMinimumMeters;
    RegionalCrustTileSample flatMicroProbe{};
    flatMicroProbe.valid = true;
    applyStageCSubMeterOutcropDetail(*flatTileC, static_cast<double>(flatTileC->key.tileX) + 0.5,
                                     static_cast<double>(flatTileC->key.tileY) + 0.5, flatMicroProbe);
    const bool subTwoMeterOutcropValid = agedSubTwoMeterBoulderPeakMeters >= 0.15 &&
                                         agedSubTwoMeterPitDepthMeters <= -0.05 &&
                                         flatMicroProbe.elevationMeters == 0.0;

    // 3. Stage C seams (< 1 mm), cache hit (<= 100 ns), cold solve (<= 35 ms), and B<->C blend on Seed 42 10 Myr.
    const auto evolvedRelief = prepareSurfaceRelief(evolvedSnapshot);
    if (!evolvedRelief || !evolvedRelief->planetaryCells) {
        return false;
    }
    const auto evolvedSource = makeRegionalCrustSourceView(*evolvedRelief->planetaryCells);
    const std::uint32_t evolvedStageCResolution = computeStageCGridResolution(evolvedSource.planetRadiusMeters);
    const core::Vector3Double probeDirection = evolvedRelief->planetaryCells->grid->cellDirections[12U];
    const auto evolvedFaceC =
        simulation::crustalImpacts::projectUnitDirectionToCubeSphereTile(probeDirection, evolvedStageCResolution);
    const std::uint32_t seamTileX = std::clamp(evolvedFaceC.tileX, 1U, evolvedStageCResolution - 2U);
    const std::uint32_t seamTileY = std::clamp(evolvedFaceC.tileY, 1U, evolvedStageCResolution - 2U);
    RegionalCrustCascadeCache evolvedCache{};
    const auto parentB =
        evolvedCache.acquireStageBTile(evolvedSource, evolvedFaceC.faceIndex, seamTileX / stageCSubdivisionsPerStageB,
                                       seamTileY / stageCSubdivisionsPerStageB, &workerQueue);
    const RegionalCrustTileKey evolvedKeyC{.sourceRunIdentity = evolvedSource.sourceRunIdentity,
                                           .sourceMatterRevision = evolvedSource.sourceMatterRevision,
                                           .sourceCrustalSurfaceRevision = evolvedSource.sourceCrustalSurfaceRevision,
                                           .faceIndex = evolvedFaceC.faceIndex,
                                           .stage = RegionalCrustTileStage::StageCOutcrop,
                                           .tileX = seamTileX,
                                           .tileY = seamTileY};
    const auto startColdC = std::chrono::steady_clock::now();
    const auto solvedEvolvedC =
        solveStageCOutcropTile(evolvedSource, *parentB, evolvedKeyC, evolvedStageCResolution, &workerQueue);
    const double evolvedColdCMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startColdC).count();
    static_cast<void>(solvedEvolvedC);

    const double stageCSeamU =
        -1.0 + 2.0 * static_cast<double>(seamTileX + 1U) / static_cast<double>(evolvedStageCResolution);
    constexpr double microEpsilon = 1.0e-10;
    double maximumStageCSeamMeters = 0.0;
    for (int slot = 0; slot < 32; ++slot) {
        const double fraction = (static_cast<double>(slot) + 0.5) / 32.0;
        const double sampleV =
            -1.0 + 2.0 * (static_cast<double>(seamTileY) + fraction) / static_cast<double>(evolvedStageCResolution);
        const auto leftDirection = simulation::crustalImpacts::cubeSphereCoordinateToUnitDirection(
            evolvedFaceC.faceIndex, stageCSeamU - microEpsilon, sampleV);
        const auto rightDirection = simulation::crustalImpacts::cubeSphereCoordinateToUnitDirection(
            evolvedFaceC.faceIndex, stageCSeamU + microEpsilon, sampleV);
        maximumStageCSeamMeters =
            std::max(maximumStageCSeamMeters,
                     std::abs(sampleRegionalCascadeStage(evolvedCache, evolvedSource, leftDirection,
                                                         RegionalCrustTileStage::StageCOutcrop, &workerQueue)
                                  .elevationMeters -
                              sampleRegionalCascadeStage(evolvedCache, evolvedSource, rightDirection,
                                                         RegionalCrustTileStage::StageCOutcrop, &workerQueue)
                                  .elevationMeters));
    }

    // Verify smooth Stage C <-> Stage B transition across [420, 480] m around the explorer (zero discontinuity).
    auto evaluateBlendedAtDistance = [&](double surfaceDistanceMeters) {
        double weight = 0.0;
        const RegionalCascadeSamplingOptions options{.anchorDistanceMeters = surfaceDistanceMeters,
                                                     .forceAuthoritativeStageB = false,
                                                     .allowNonBlockingVisualFallback = false,
                                                     .allowStageCVisualDetail = true};
        return sampleRegionalCascadeBlended(evolvedCache, evolvedSource, probeDirection, options, weight, &workerQueue);
    };
    const auto insideStageC = evaluateBlendedAtDistance(stageCVisualFullRadiusMeters - 1.0e-3);
    const auto enterBlend = evaluateBlendedAtDistance(stageCVisualFullRadiusMeters + 1.0e-3);
    const auto midpointBlend =
        evaluateBlendedAtDistance(0.5 * (stageCVisualFullRadiusMeters + stageCVisualFadeEndRadiusMeters));
    const auto exitBlend = evaluateBlendedAtDistance(stageCVisualFadeEndRadiusMeters - 1.0e-3);
    const auto outsideStageB = evaluateBlendedAtDistance(stageCVisualFadeEndRadiusMeters + 1.0e-3);
    const double stageCBlendBoundaryJumpMeters =
        std::max(std::abs(insideStageC.elevationMeters - enterBlend.elevationMeters),
                 std::abs(exitBlend.elevationMeters - outsideStageB.elevationMeters));
    const double expectedMidpointElevation = 0.5 * (insideStageC.elevationMeters + outsideStageB.elevationMeters);
    const bool stageCBlendValid = std::isfinite(midpointBlend.elevationMeters) &&
                                  stageCBlendBoundaryJumpMeters < 1.0e-4 &&
                                  std::abs(midpointBlend.elevationMeters - expectedMidpointElevation) < 1.0e-4;

    // Cache hit timing on Stage C (target <= 100 ns = 0.00010 ms).
    constexpr int hitProbes = 20'000;
    double hitSink = 0.0;
    const auto hitStart = std::chrono::steady_clock::now();
    for (int probe = 0; probe < hitProbes; ++probe) {
        hitSink += sampleRegionalCascadeStage(evolvedCache, evolvedSource, probeDirection,
                                              RegionalCrustTileStage::StageCOutcrop)
                       .elevationMeters;
    }
    const double meanStageCHitNanoseconds =
        std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - hitStart).count() /
        static_cast<double>(hitProbes);
    if (!std::isfinite(hitSink)) {
        return false;
    }

    // 4. P0 MANDATORY HOT EARLY-PLANET BENCHMARK: Seed 42 Step 2 (2 Myr molten magma ocean!).
    planetRun::PlanetRun hotRun{};
    planetRun::Configuration hotConfiguration{};
    hotConfiguration.seed = 42U;
    hotConfiguration.surfaceRefinements = 4U;
    hotConfiguration.stepCount = 4568U;
    hotConfiguration.targetStep = 2U;
    hotConfiguration.mixingAmplitude = 0.05;
    std::shared_ptr<const planetRun::Snapshot> step2Snapshot;
    if (hotRun.start(hotConfiguration)) {
        for (int iteration = 0; iteration < 6000; ++iteration) {
            const auto status = hotRun.read();
            if (status.phase == planetRun::Phase::paused && status.snapshot && status.snapshot->sample) {
                step2Snapshot = status.snapshot;
                break;
            }
            if (status.phase == planetRun::Phase::failed) {
                break;
            }
            std::this_thread::sleep_for(std::chrono::milliseconds(5));
        }
    }
    double hotStep2ColdAMilliseconds = 1.0e9;
    double hotStep2ColdBMilliseconds = 1.0e9;
    double hotStep2ColdCMilliseconds = 1.0e9;
    if (step2Snapshot) {
        const auto hotRelief = prepareSurfaceRelief(*step2Snapshot);
        if (hotRelief && hotRelief->planetaryCells && hotRelief->planetaryCells->grid) {
            const auto hotSource = makeRegionalCrustSourceView(*hotRelief->planetaryCells);
            const std::uint32_t stageAResolution = computeStageAGridResolution(hotSource.planetRadiusMeters);
            const std::uint32_t stageBResolution = computeStageBGridResolution(hotSource.planetRadiusMeters);
            const std::uint32_t stageCResolutionHot = computeStageCGridResolution(hotSource.planetRadiusMeters);
            const core::Vector3Double hotDirection = hotRelief->planetaryCells->grid->cellDirections[0U];
            const auto faceA =
                simulation::crustalImpacts::projectUnitDirectionToCubeSphereTile(hotDirection, stageAResolution);
            const auto faceB =
                simulation::crustalImpacts::projectUnitDirectionToCubeSphereTile(hotDirection, stageBResolution);
            const auto faceC =
                simulation::crustalImpacts::projectUnitDirectionToCubeSphereTile(hotDirection, stageCResolutionHot);
            const RegionalCrustTileKey keyA{hotSource.sourceRunIdentity,
                                            hotSource.sourceMatterRevision,
                                            hotSource.sourceCrustalSurfaceRevision,
                                            faceA.faceIndex,
                                            RegionalCrustTileStage::StageAMacro,
                                            faceA.tileX,
                                            faceA.tileY};
            const RegionalCrustTileKey keyB{hotSource.sourceRunIdentity,
                                            hotSource.sourceMatterRevision,
                                            hotSource.sourceCrustalSurfaceRevision,
                                            faceB.faceIndex,
                                            RegionalCrustTileStage::StageBMicro,
                                            faceB.tileX,
                                            faceB.tileY};
            const RegionalCrustTileKey keyC{hotSource.sourceRunIdentity,
                                            hotSource.sourceMatterRevision,
                                            hotSource.sourceCrustalSurfaceRevision,
                                            faceC.faceIndex,
                                            RegionalCrustTileStage::StageCOutcrop,
                                            faceC.tileX,
                                            faceC.tileY};
            const auto stageAStart = std::chrono::steady_clock::now();
            const auto tileA = solveStageAMacroTile(hotSource, keyA, stageAResolution, &workerQueue);
            hotStep2ColdAMilliseconds =
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - stageAStart).count();
            const auto stageBStart = std::chrono::steady_clock::now();
            const auto tileB = solveStageBMicroTile(hotSource, tileA, keyB, stageBResolution, &workerQueue);
            hotStep2ColdBMilliseconds =
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - stageBStart).count();
            const auto stageCStart = std::chrono::steady_clock::now();
            const auto tileC = solveStageCOutcropTile(hotSource, tileB, keyC, stageCResolutionHot, &workerQueue);
            hotStep2ColdCMilliseconds =
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - stageCStart).count();
            static_cast<void>(tileC);
        }
    }

    std::printf(
        "  [4G-4e] stage-c flatZero=%d agedPlain(relief=%.2f m boulder=%.2f m pit=%.2f m 1T==4T=%d cold=%.2f ms) | "
        "evolved10Myr(coldC=%.2f ms hit=%.1f ns seam=%.6f m blendJump=%.4f m)\n",
        flatStageCZero ? 1 : 0, agedOutcropReliefMeters, agedSubTwoMeterBoulderPeakMeters,
        agedSubTwoMeterPitDepthMeters, agedBitwiseIdentical ? 1 : 0, agedColdCMilliseconds, evolvedColdCMilliseconds,
        meanStageCHitNanoseconds, maximumStageCSeamMeters, stageCBlendBoundaryJumpMeters);
    std::printf("  [4G-4e] hot-step2-2Myr-benchmark coldA=%.2f ms coldB=%.2f ms coldC=%.2f ms\n",
                hotStep2ColdAMilliseconds, hotStep2ColdBMilliseconds, hotStep2ColdCMilliseconds);
    return flatStageCZero && agedBitwiseIdentical && agedOutcropReliefMeters >= 0.8 && subTwoMeterOutcropValid &&
           agedColdCMilliseconds <= 35.0 && evolvedColdCMilliseconds <= 35.0 && meanStageCHitNanoseconds <= 100.0 &&
           maximumStageCSeamMeters <= 0.001 && stageCBlendValid && hotStep2ColdAMilliseconds <= 80.0 &&
           hotStep2ColdBMilliseconds <= 60.0 && hotStep2ColdCMilliseconds <= 50.0;
}

} // namespace derivean::engine::test
