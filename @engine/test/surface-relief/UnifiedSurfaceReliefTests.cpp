// Cohesive unified surface-relief, live Day-Time bolide parity, mixed-crust phase consistency, and external bolide
// momentum diagnostics regression suite (~615 lines).
#include "surface-relief/UnifiedSurfaceReliefTests.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-impacts/fn/EvolveColumnImpacts.hpp"
#include "column-impacts/fn/SampleColumnImpactProperties.hpp"
#include "crustal-impacts/fn/GenerateBolideImpactStream.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "planet-columns/fn/ColumnCrustProperties.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-diagnostics/fn/ReadPlanetInventory.hpp"
#include "planet-diagnostics/fn/ReadPlanetMaterialTotals.hpp"
#include "planet-interval/fn/CompareMaterialEndpoints.hpp"
#include "planet-run/schema/Configuration.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"
#include "surface-bolides/fn/BuildDynamicBolideVoxels.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-bolides/fn/ForecastUpcomingBolideImpacts.hpp"
#include "surface-flow-patch/fn/InterpolateAuthoritativeFlowColumn.hpp"
#include "surface-flow-patch/fn/ReadAuthoritativeFlowColumn.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-relief/fn/ReadSurfaceColumnProperties.hpp"
#include "surface-relief/fn/SampleAuthoritativeSurfaceElevation.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <numbers>
#include <stop_token>

namespace derivean::engine::test {
namespace {

bool checkImpactCraterSamplerParityAndReconciliation(const planetRun::Snapshot& baseSnapshot) {
    if (!baseSnapshot.sample || !baseSnapshot.sample->columns) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: missing columns on base snapshot\n");
        return false;
    }

    // Clone snapshot with a 60 km sub-resolution solid macro crater at cell 0 so all three authoritative elevation
    // samplers (samplePlanetarySurfaceWithHint, UnifiedAuthoritativeElevationSampler, sampleAuthoritativeSurfaceDatum)
    // must observe the exact same crater bowl and rim relief (< 1e-6 m drift).
    auto modifiedColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*baseSnapshot.sample->columns);
    modifiedColumns->revision += 1U;
    const auto& grid = *modifiedColumns->grid;
    const core::Vector3Double craterCenter = grid.cellDirections[0U];
    const double gravity = modifiedColumns->parameters.surfaceGravityMetersPerSecondSquared;
    const double radiusMeters = modifiedColumns->parameters.referenceRadiusMeters;
    const auto dimensions = simulation::crustalImpacts::computeVolumeConservingCraterDimensions(60'000.0, gravity);
    static_cast<void>(modifiedColumns->impactCraters.macroCraters.append(simulation::crustalImpacts::ImpactCraterRecord{
        .centerDirectionX = static_cast<float>(craterCenter.coordinateX),
        .centerDirectionY = static_cast<float>(craterCenter.coordinateY),
        .centerDirectionZ = static_cast<float>(craterCenter.coordinateZ),
        .rimRadiusMeters = static_cast<float>(dimensions.rimRadiusMeters),
        .excavationDepthMeters = static_cast<float>(dimensions.excavationDepthMeters),
        .rimHeightMeters = static_cast<float>(dimensions.rimHeightMeters),
        .centralUpliftHeightMeters = static_cast<float>(dimensions.centralUpliftHeightMeters),
        .burialFillMeters = 0.0F,
        .degradationFraction = 0.0F,
        .complexityBlend = static_cast<float>(dimensions.complexityBlend),
        .impactAngleRadians = static_cast<float>(0.35 * std::numbers::pi),
        .impactAzimuthRadians = 0.0F,
        .hostCellIndex = 0U,
    }));
    modifiedColumns->impactCraters.referenceGravityMetersPerSecondSquared = gravity;
    modifiedColumns->impactCraters.elapsedBombardmentSeconds = 1.0e14;
    modifiedColumns->impactCraters.elapsedBombardmentWholeSeconds = 100'000'000'000'000LL;

    auto modifiedSample = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
    modifiedSample->columns = modifiedColumns;
    planetRun::Snapshot craterSnapshot = baseSnapshot;
    craterSnapshot.sample = modifiedSample;

    const auto craterRelief = surfaceExplorer::prepareSurfaceRelief(craterSnapshot);
    if (!craterRelief || !craterRelief->planetaryCells || !craterRelief->planetaryCells->hasImpactCraters) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: crater relief failed to activate impact craters\n");
        return false;
    }

    const auto unifiedSampler = surfaceExplorer::UnifiedAuthoritativeElevationSampler::create(craterSnapshot);
    const core::Vector3Double rimDirection = core::normalizeVector(core::addVectors(
        craterCenter, core::scaleVector(grid.cellEastTangents[0U], dimensions.rimRadiusMeters / radiusMeters)));

    const auto verifyPointParity = [&](const char* label, const core::Vector3Double& direction,
                                       bool expectNegativeBowl) -> bool {
        const glm::dvec3 directionGlm{direction.coordinateX, direction.coordinateY, direction.coordinateZ};
        std::uint32_t hintPlanetary = surfaceExplorer::invalidDelaunayTriangleHint;
        double planetaryElevation = 0.0;
        static_cast<void>(surfaceExplorer::samplePlanetarySurfaceWithHint(*craterRelief->planetaryCells, directionGlm,
                                                                          hintPlanetary, &planetaryElevation));
        std::uint32_t hintUnified = surfaceExplorer::invalidDelaunayTriangleHint;
        const double unifiedElevation = unifiedSampler.sampleElevationMeters(directionGlm, hintUnified);
        const auto datum = surfaceExplorer::sampleAuthoritativeSurfaceDatum(craterSnapshot, direction);

        const double baseElevation =
            surfaceExplorer::sampleAuthoritativeSurfaceDatum(baseSnapshot, direction).elevationMeters;
        const double delta = datum.elevationMeters - baseElevation;
        if (expectNegativeBowl ? !(delta < -100.0) : !(delta > 50.0)) {
            std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: %s expected crater relief, got delta=%.3f m\n",
                         label, delta);
            return false;
        }
        if (std::abs(planetaryElevation - unifiedElevation) > 1.0e-6 ||
            std::abs(planetaryElevation - datum.elevationMeters) > 1.0e-6) {
            std::fprintf(
                stderr, "[FAIL] UnifiedSurfaceReliefTests: %s elevation drift planetary=%.6f unified=%.6f datum=%.6f\n",
                label, planetaryElevation, unifiedElevation, datum.elevationMeters);
            return false;
        }
        const core::Vector3Double contactPoint =
            core::scaleVector(direction, datum.surfaceRadiusMeters * (1.0 - 1.0e-12));
        const auto reading = planetView::inspectPosition(craterSnapshot, contactPoint);
        if (!reading.occupied || std::abs(reading.surfaceRadiusMeters - datum.surfaceRadiusMeters) > 1.0e-6 ||
            reading.depthBelowSurfaceMeters > 1.0e-3) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: %s inspectPosition mismatch occupied=%d depth=%.6f m\n",
                         label, static_cast<int>(reading.occupied), reading.depthBelowSurfaceMeters);
            return false;
        }
        const core::Vector3Double aboveSurfacePoint = core::scaleVector(direction, datum.surfaceRadiusMeters + 5.0);
        if (planetView::inspectPosition(craterSnapshot, aboveSurfacePoint).occupied) {
            std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: %s point +5 m above surface marked occupied\n",
                         label);
            return false;
        }
        return true;
    };

    if (!verifyPointParity("crater center", craterCenter, true) ||
        !verifyPointParity("crater rim", rimDirection, false)) {
        return false;
    }

    // Verify surfaceIronMassKilograms constituent-volume bulk density, thickness, & phase-weighted liquid mass parity
    // across surface relief, authoritative flow column reader, planet diagnostics, and planet view inspection.
    modifiedColumns->surfaceIronMassKilograms[1U] =
        0.25 * (modifiedColumns->basaltMassKilograms[1U] + modifiedColumns->felsicMassKilograms[1U]);
    modifiedColumns->surfaceLiquidFraction[1U] = 0.50;
    modifiedColumns->crustTemperatureKelvin[1U] = 1420.0;
    modifiedColumns->revision += 1U;
    const auto bulk1 = simulation::planetColumns::computeColumnCrustBulkProperties(*modifiedColumns, 1U);
    const auto surfaceProperties1 = surfaceExplorer::readSurfaceColumnProperties(craterSnapshot, 1U);
    const auto flowColumn1 = surfaceFlowPatch::readAuthoritativeFlowColumnData(craterSnapshot, 1U);
    const auto updatedCraterRelief = surfaceExplorer::prepareSurfaceRelief(craterSnapshot);
    const auto planetInventory1 = planetDiagnostics::readPlanetInventory(craterSnapshot);
    double expectedPlanetarySilicateLiquidMass = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < modifiedColumns->columnCount(); ++cellIndex) {
        expectedPlanetarySilicateLiquidMass +=
            (modifiedColumns->basaltMassKilograms[cellIndex] + modifiedColumns->felsicMassKilograms[cellIndex]) *
            modifiedColumns->surfaceLiquidFraction[cellIndex];
    }
    const double expectedBulkLiquidFraction1 =
        (bulk1.silicateMassKilograms * 0.50) / std::max(bulk1.totalMassKilograms, 1.0);
    const double expectedSilicateLiquidMass1 = bulk1.silicateMassKilograms * 0.50;
    const double expectedCell1SilicateThicknessMeters =
        (modifiedColumns->basaltMassKilograms[1U] /
         (simulation::planetColumns::referenceBasaltDensityKilogramsPerCubicMeter * grid.cellAreasSquareMeters[1U])) +
        (modifiedColumns->felsicMassKilograms[1U] /
         (simulation::planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * grid.cellAreasSquareMeters[1U]));
    const double expectedCell1MobileFluidDepthMeters =
        std::clamp(expectedCell1SilicateThicknessMeters * 0.50, 0.0, 200.0);
    const core::Vector3Double cell1Direction = grid.cellDirections[1U];
    const auto datum1 = surfaceExplorer::sampleAuthoritativeSurfaceDatum(craterSnapshot, cell1Direction);
    const double probeDepthInsideIronAugmentedCrust = bulk1.totalThicknessMeters - 50.0;
    const auto ironCrustReading = planetView::inspectPosition(
        craterSnapshot,
        core::scaleVector(cell1Direction, datum1.surfaceRadiusMeters - probeDepthInsideIronAugmentedCrust));
    const auto mobileLayerSample1 = surfaceFlowPatch::evaluateInitialMobileLayerSample(flowColumn1);
    const auto flowCellState1 = surfaceFlowPatch::buildInitialSurfaceFlowCellState(
        flowColumn1, flowColumn1.elevationMeters, mobileLayerSample1.mobileDepthMeters,
        mobileLayerSample1.temperatureKelvin, mobileLayerSample1.liquidMassFraction, 0.0);
    const double expectedSilicateLavaDensity1 =
        bulk1.silicateMassKilograms /
        std::max((modifiedColumns->basaltMassKilograms[1U] /
                  simulation::planetColumns::referenceBasaltDensityKilogramsPerCubicMeter) +
                     (modifiedColumns->felsicMassKilograms[1U] /
                      simulation::planetColumns::referenceFelsicDensityKilogramsPerCubicMeter),
                 1.0);
    if (std::abs(surfaceProperties1.densityKilogramsPerCubicMeter - bulk1.bulkDensityKilogramsPerCubicMeter) > 1.0e-6 ||
        std::abs(surfaceProperties1.liquidFraction - expectedBulkLiquidFraction1) > 1.0e-9 || !flowColumn1.valid ||
        std::abs(flowColumn1.shellThicknessMeters - bulk1.totalThicknessMeters) > 1.0e-6 ||
        std::abs(flowColumn1.mixture.totalMassKilograms - bulk1.silicateMassKilograms) > 1.0e-6 ||
        std::abs(flowColumn1.mixture.liquidMassKilograms - expectedSilicateLiquidMass1) > 1.0e-6 ||
        std::abs(flowColumn1.mixture.densityKilogramsPerCubicMeter - expectedSilicateLavaDensity1) > 1.0e-6 ||
        std::abs(flowCellState1.densityKilogramsPerCubicMeter - expectedSilicateLavaDensity1) > 1.0e-6 ||
        std::abs(flowColumn1.liquidMassFraction - expectedBulkLiquidFraction1) > 1.0e-9 || !updatedCraterRelief ||
        !updatedCraterRelief->planetaryCells ||
        std::abs(static_cast<double>(updatedCraterRelief->planetaryCells->cellLiquidMassFractions[1U]) -
                 expectedBulkLiquidFraction1) > 1.0e-5 ||
        std::abs(static_cast<double>(updatedCraterRelief->planetaryCells->cellMobileFluidDepthMeters[1U]) -
                 expectedCell1MobileFluidDepthMeters) > 1.0e-4 ||
        !planetInventory1.thermodynamics ||
        std::abs(planetInventory1.thermodynamics->liquidMassKilograms - expectedPlanetarySilicateLiquidMass) >
            1.0e-9 * std::max(expectedPlanetarySilicateLiquidMass, 1.0) ||
        !ironCrustReading.occupied || ironCrustReading.layerIndex != 2U ||
        std::abs(ironCrustReading.densityKilogramsPerCubicMeter - bulk1.bulkDensityKilogramsPerCubicMeter) > 1.0e-6 ||
        std::abs(ironCrustReading.liquidMassFraction - expectedBulkLiquidFraction1) > 1.0e-9) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: surfaceIron constituent-volume/phase mismatch across relief, "
                     "flow, diagnostics, and view\n");
        return false;
    }

    // Verify half-open [begin, end) live macro-stream reconciliation: < retires, == retains, local edit preserved.
    auto liveLedger = std::make_shared<surfaceBolides::LiveBolideCraterLedger>();
    liveLedger->ledgerRevision = 1U;
    surfaceBolides::PersistentBolideCraterEdit committedMacroEdit{};
    committedMacroEdit.eventIdentifier = 1001U;
    committedMacroEdit.impactTimestamp = surfaceBolides::ExactBolideTimestamp{50'000'000'000'000LL, 0.0};
    committedMacroEdit.isMacroStreamEvent = true;
    surfaceBolides::PersistentBolideCraterEdit boundaryMacroEdit{};
    boundaryMacroEdit.eventIdentifier = 1003U;
    boundaryMacroEdit.impactTimestamp = surfaceBolides::ExactBolideTimestamp{100'000'000'000'000LL, 0.0};
    boundaryMacroEdit.isMacroStreamEvent = true;
    surfaceBolides::PersistentBolideCraterEdit localEdit{};
    localEdit.eventIdentifier = 1002U;
    localEdit.impactTimestamp = surfaceBolides::ExactBolideTimestamp{50'000'000'000'000LL, 0.0};
    localEdit.isMacroStreamEvent = false;
    static_cast<void>(liveLedger->craters.append(committedMacroEdit));
    static_cast<void>(liveLedger->craters.append(boundaryMacroEdit));
    static_cast<void>(liveLedger->craters.append(localEdit));

    const auto reconciled = surfaceBolides::reconcileLiveBolideCraterLedgerWithCommittedBombardment(
        liveLedger,
        surfaceBolides::ExactBolideTimestamp{modifiedColumns->impactCraters.elapsedBombardmentWholeSeconds,
                                             modifiedColumns->impactCraters.elapsedBombardmentFractionalSeconds});
    if (!reconciled || reconciled->craters.size() != 2U || reconciled->craters[0U].eventIdentifier != 1003U ||
        reconciled->craters[1U].eventIdentifier != 1002U) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: half-open macro-stream crater reconciliation failed\n");
        return false;
    }
    // Verify append failure during reconciliation preserves the original valid ledger intact without losing local data.
    auto constrainedLedger = std::make_shared<surfaceBolides::LiveBolideCraterLedger>(*liveLedger);
    constrainedLedger->craters.setMaximumRecordCount(1U);
    const auto failedReconcile = surfaceBolides::reconcileLiveBolideCraterLedgerWithCommittedBombardment(
        constrainedLedger,
        surfaceBolides::ExactBolideTimestamp{modifiedColumns->impactCraters.elapsedBombardmentWholeSeconds,
                                             modifiedColumns->impactCraters.elapsedBombardmentFractionalSeconds});
    if (failedReconcile.get() != constrainedLedger.get() || failedReconcile->craters.size() != 3U) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: failed reconciliation did not preserve original ledger\n");
        return false;
    }

    // Verify canonical seed==0 parity and authoritative molten target sampling in Day-Time bolide forecast.
    const auto speciesCatalog =
        simulation::crustalImpacts::resolveBolideSpeciesCatalog(simulation::thermodynamics::defaultComponentLaws());
    const double escapeSpeed = std::sqrt(2.0 * gravity * radiusMeters);
    const auto seedZeroPlanetary = simulation::crustalImpacts::generateBolideImpactStream(0U, 0.0, 2.0e10, radiusMeters,
                                                                                          escapeSpeed, speciesCatalog);
    if (seedZeroPlanetary.empty()) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: expected seed-0 planetary bolide in [0, 2e10 s)\n");
        return false;
    }
    const double firstArrivalSeconds = seedZeroPlanetary.front().impactTimeSeconds;
    surfaceBolides::BolideForecastQuery seedZeroQuery{};
    seedZeroQuery.planetSeed = 0U;
    seedZeroQuery.startTimestamp =
        surfaceBolides::ExactBolideTimestamp{static_cast<std::int64_t>(std::floor(firstArrivalSeconds)) - 2LL, 0.0};
    seedZeroQuery.lookaheadDurationSeconds = 5.0;
    seedZeroQuery.maximumForecastCount = 8U;
    seedZeroQuery.planetRadiusMeters = radiusMeters;
    seedZeroQuery.surfaceGravityMetersPerSecondSquared = gravity;
    seedZeroQuery.escapeVelocityMetersPerSecond = escapeSpeed;
    seedZeroQuery.speciesCatalog = speciesCatalog;
    seedZeroQuery.sampleTargetAtDirection = [&](const core::Vector3Double& directionUnit) {
        const std::uint32_t cell = world::voronoiSphere::locateVoronoiCell(grid, directionUnit);
        return simulation::columnImpacts::sampleColumnImpactTargetProperties(*baseSnapshot.sample->columns, cell,
                                                                             escapeSpeed);
    };
    const auto seedZeroForecasts = surfaceBolides::forecastUpcomingBolideImpacts(seedZeroQuery);
    bool matchedSeedZeroMacroOnMoltenTarget = false;
    for (const auto& forecast : seedZeroForecasts) {
        if (forecast.isMacroStreamEvent && !forecast.hitsSolidCrust &&
            std::abs(forecast.impactTimeSeconds - firstArrivalSeconds) < 1.0e-3) {
            matchedSeedZeroMacroOnMoltenTarget = true;
            break;
        }
    }
    if (!matchedSeedZeroMacroOnMoltenTarget) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: seed-0 macro stream parity or molten target sampling failed\n");
        return false;
    }

    // Verify query-start-independent macro timestamp & eventIdentifier at ~100 Myr (bucket 4000), single activation,
    // single delivery across consecutive 0.125 s frames, shared response energy/volume parity, and exact sub-second
    // retirement without double excavation.
    constexpr std::int64_t bucket4000StartWhole = 4000LL * 25'000LL * simulation::chronology::secondsPerJulianYear;
    const auto bucket4000Events = simulation::crustalImpacts::generateBolideImpactStreamInExactWindow(
        42U, bucket4000StartWhole, 0.0, bucket4000StartWhole + 25'000LL * simulation::chronology::secondsPerJulianYear,
        0.0, radiusMeters, escapeSpeed, speciesCatalog);
    if (bucket4000Events.empty()) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: expected seed-42 macro event in bucket 4000\n");
        return false;
    }
    const auto& hundredMillionYearEvent = bucket4000Events.front();
    const surfaceBolides::ExactBolideTimestamp exactArrival{hundredMillionYearEvent.impactWholeSeconds,
                                                            hundredMillionYearEvent.impactFractionalSeconds};
    const auto exactSubSecondSlice = simulation::crustalImpacts::generateBolideImpactStreamInExactWindow(
        42U, exactArrival.wholeSeconds, exactArrival.fractionalSeconds,
        surfaceBolides::advanceBolideTimestamp(exactArrival, 0.125).wholeSeconds,
        surfaceBolides::advanceBolideTimestamp(exactArrival, 0.125).fractionalSeconds, radiusMeters, escapeSpeed,
        speciesCatalog);
    if (exactSubSecondSlice.size() != 1U ||
        exactSubSecondSlice.front().impactWholeSeconds != exactArrival.wholeSeconds) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: exact [T, T+0.125 s) window collapsed at 100 Myr\n");
        return false;
    }

    const auto findMacroForecastFrom = [&](const surfaceBolides::ExactBolideTimestamp& scanStart) {
        surfaceBolides::BolideForecastQuery query{};
        query.planetSeed = 42U;
        query.startTimestamp = scanStart;
        query.lookaheadDurationSeconds = 5.0;
        query.maximumForecastCount = 16U;
        query.planetRadiusMeters = radiusMeters;
        query.surfaceGravityMetersPerSecondSquared = gravity;
        query.escapeVelocityMetersPerSecond = escapeSpeed;
        query.speciesCatalog = speciesCatalog;
        query.filterByObserverRange = true;
        query.observerDirectionUnit = hundredMillionYearEvent.impactDirectionUnit;
        query.maximumObserverSurfaceRangeMeters = 250'000.0;
        for (const auto& forecast : surfaceBolides::forecastUpcomingBolideImpacts(query)) {
            if (forecast.isMacroStreamEvent) {
                return std::optional<surfaceBolides::UpcomingBolideForecast>{forecast};
            }
        }
        return std::optional<surfaceBolides::UpcomingBolideForecast>{};
    };
    const surfaceBolides::ExactBolideTimestamp scanStartA = surfaceBolides::advanceBolideTimestamp(exactArrival, -1.0);
    const surfaceBolides::ExactBolideTimestamp scanStartB =
        surfaceBolides::advanceBolideTimestamp(exactArrival, -0.875);
    const auto forecastA = findMacroForecastFrom(scanStartA);
    const auto forecastB = findMacroForecastFrom(scanStartB);
    if (!forecastA || !forecastB || forecastA->eventIdentifier != forecastB->eventIdentifier ||
        forecastA->impactTimestamp != exactArrival || forecastB->impactTimestamp != exactArrival) {
        std::fprintf(
            stderr, "[FAIL] UnifiedSurfaceReliefTests: 100 Myr macro event identity drifted across fractional scans\n");
        return false;
    }

    // Verify single-species silicate-only catalog never misclassifies live forecasted projectiles as metallic iron.
    const std::array<simulation::thermodynamics::ComponentLaw, 1U> singleSilicateLaws{
        simulation::thermodynamics::ComponentLaw{
            .equationOfState = simulation::thermodynamics::basaltEquationOfState,
        }};
    const auto singleSilicateCatalog = simulation::crustalImpacts::resolveBolideSpeciesCatalog(singleSilicateLaws);
    surfaceBolides::BolideForecastQuery singleSpeciesQuery{};
    singleSpeciesQuery.planetSeed = 42U;
    singleSpeciesQuery.startTimestamp = scanStartA;
    singleSpeciesQuery.lookaheadDurationSeconds = 5.0;
    singleSpeciesQuery.maximumForecastCount = 16U;
    singleSpeciesQuery.planetRadiusMeters = radiusMeters;
    singleSpeciesQuery.surfaceGravityMetersPerSecondSquared = gravity;
    singleSpeciesQuery.escapeVelocityMetersPerSecond = escapeSpeed;
    singleSpeciesQuery.speciesCatalog = singleSilicateCatalog;
    for (const auto& singleSpeciesForecast : surfaceBolides::forecastUpcomingBolideImpacts(singleSpeciesQuery)) {
        if (singleSpeciesForecast.isMetallicIron) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: single-species silicate forecast classified as metallic\n");
            return false;
        }
    }

    // Step LiveSurfaceBolideSystem in 0.125 s frames across [T - 1.0 s, T + 0.25 s] on solid crust: must activate once,
    // deliver once with exact computeBolideImpactResponse shock energy & accreted volume, and retire immediately upon
    // a fractional-second planetary commit inside the same integer second (zero double excavation).
    surfaceBolides::LiveSurfaceBolideSystem liveSystem{};
    surfaceBolides::synchronizeLiveSurfaceBolideSystem(liveSystem, baseSnapshot.runIdentity, modifiedColumns->revision,
                                                       42U, radiusMeters, gravity, escapeSpeed, scanStartA, {});
    simulation::crustalImpacts::LocalImpactTargetProperties solidTarget{};
    solidTarget.surfaceGravityMetersPerSecondSquared = gravity;
    solidTarget.escapeVelocityMetersPerSecond = escapeSpeed;
    solidTarget.planetRadiusMeters = radiusMeters;
    solidTarget.surfaceSkinTemperatureKelvin = 290.0;
    solidTarget.surfaceFluidMobilityFactor = 0.0;
    const auto expectedSharedResponse =
        simulation::crustalImpacts::computeBolideImpactResponse(hundredMillionYearEvent, solidTarget);
    const glm::dvec3 observerDirection{hundredMillionYearEvent.impactDirectionUnit.coordinateX,
                                       hundredMillionYearEvent.impactDirectionUnit.coordinateY,
                                       hundredMillionYearEvent.impactDirectionUnit.coordinateZ};
    std::size_t macroDeliveryCount = 0U;
    std::size_t maximumSimultaneousMacroIncoming = 0U;
    double deliveredShockThermalEnergyJoules = 0.0;
    double deliveredCraterEditShockEnergyJoules = 0.0;
    double deliveredAccretedVolumeCubicMeters = 0.0;
    surfaceBolides::ExactBolideTimestamp frameCursor = scanStartA;
    // Advance across [T - 1.0 s, T + 22.0 s] in 0.125 s frames so discrete ballistic ejecta actually land into
    // depositedVoxelPatches before fractional-second planetary reconciliation runs.
    for (int frameIndex = 0; frameIndex < 184; ++frameIndex) {
        frameCursor = surfaceBolides::advanceBolideTimestamp(frameCursor, 0.125);
        const auto stepOutcome = surfaceBolides::advanceLiveSurfaceBolideSystem(
            liveSystem, frameCursor, *craterRelief, solidTarget, speciesCatalog, observerDirection, 0.0,
            forecastA->eventIdentifier);
        std::size_t activeMacroCount = 0U;
        for (const auto& active : liveSystem.incomingBolides) {
            if (active.forecast.eventIdentifier == forecastA->eventIdentifier) {
                ++activeMacroCount;
            }
        }
        maximumSimultaneousMacroIncoming = std::max(maximumSimultaneousMacroIncoming, activeMacroCount);
        for (const auto& delivered : stepOutcome.newlyImpactedEvents) {
            if (delivered.forecast.eventIdentifier == forecastA->eventIdentifier) {
                ++macroDeliveryCount;
                deliveredShockThermalEnergyJoules = delivered.shockThermalEnergyJoules;
                deliveredCraterEditShockEnergyJoules =
                    delivered.craterEdit ? delivered.craterEdit->shockThermalEnergyJoules : 0.0;
                deliveredAccretedVolumeCubicMeters = delivered.forecast.predictedAccretedVolumeCubicMeters;
            }
        }
    }
    const std::size_t craterCountBeforeRetire = liveSystem.craterLedger ? liveSystem.craterLedger->craters.size() : 0U;
    const std::size_t depositedPatchCountBeforeRetire =
        liveSystem.craterLedger ? liveSystem.craterLedger->depositedVoxelPatches.size() : 0U;
    if (depositedPatchCountBeforeRetire == 0U || liveSystem.craterLedger->depositedVoxelPatches[0U].columns.empty()) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: expected landed macro ejecta patches by T+22 s\n");
        return false;
    }
    const auto& landedPatch = liveSystem.craterLedger->depositedVoxelPatches[0U];
    const auto& landedColumn = landedPatch.columns.front();
    const double landedOffsetEast = (static_cast<double>(landedColumn.cellX) + 0.5) * 0.25;
    const double landedOffsetSouth = (static_cast<double>(landedColumn.cellY) + 0.5) * 0.25;
    const glm::dvec3 landedVoxelDirection =
        glm::normalize(landedPatch.chartUpUnit * landedPatch.planetRadiusMeters +
                       landedPatch.chartEastUnit * landedOffsetEast + landedPatch.chartSouthUnit * landedOffsetSouth);

    // Verify grazing-angle (< 0.05 rad) buildPersistentBolideCraterEdit matches computeBolideImpactResponse exactly.
    simulation::crustalImpacts::PhysicalBolideImpactEvent grazingEvent = hundredMillionYearEvent;
    grazingEvent.impactAngleRadians = 0.028469; // 1.63 deg grazing strike (< 0.05 rad)
    const auto grazingResponse = simulation::crustalImpacts::computeBolideImpactResponse(grazingEvent, solidTarget);
    surfaceBolides::UpcomingBolideForecast grazingForecast = *forecastA;
    grazingForecast.impactAngleRadians = grazingEvent.impactAngleRadians;
    grazingForecast.kineticEnergyJoules = grazingEvent.kineticEnergyJoules;
    grazingForecast.predictedShockThermalEnergyJoules = grazingResponse.shockThermalEnergyJoules;
    const auto grazingCraterEdit = surfaceBolides::buildPersistentBolideCraterEdit(
        grazingForecast, radiusMeters, 290.0, glm::vec3{0.12f}, speciesCatalog, gravity);
    if (std::abs(grazingCraterEdit.shockThermalEnergyJoules - grazingResponse.shockThermalEnergyJoules) >
        1.0e-9 * std::max(grazingResponse.shockThermalEnergyJoules, 1.0)) {
        std::fprintf(
            stderr,
            "[FAIL] UnifiedSurfaceReliefTests: grazing buildPersistentBolideCraterEdit shock energy diverged\n");
        return false;
    }

    // Commit a fractional-second planetary impact step [N + 0.250, N + 0.375) inside the SAME integer second N so
    // planetary macroCraters records the crater while elapsedBombardmentWholeSeconds == N and fraction == 0.375.
    auto committedColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*baseSnapshot.sample->columns);
    for (std::uint32_t cellIndex = 0U; cellIndex < committedColumns->columnCount(); ++cellIndex) {
        committedColumns->surfaceTemperatureKelvin[cellIndex] = 290.0;
        committedColumns->crustTemperatureKelvin[cellIndex] = 500.0;
        committedColumns->surfaceLiquidFraction[cellIndex] = 0.0;
        committedColumns->lithosphereThicknessMeters[cellIndex] = 80'000.0;
        const auto bulkCell = simulation::planetColumns::computeColumnCrustBulkProperties(*committedColumns, cellIndex);
        committedColumns->crustInternalEnergyJoules[cellIndex] =
            bulkCell.totalMassKilograms * simulation::planetColumns::crustSpecificEnthalpyJoulesPerKilogram(
                                              500.0, bulkCell.felsicMassFraction, bulkCell.ironMassFraction);
        committedColumns->impactCraters.cellSurfaceGenerationId[cellIndex] = 0U;
    }
    committedColumns->revision = modifiedColumns->revision + 1U;
    const auto arrivalFractionFloorEighth =
        static_cast<std::uint64_t>(std::floor(exactArrival.fractionalSeconds * 8.0));
    const simulation::time::PhysicalInterval fractionalCommitInterval{
        .beginSeconds =
            simulation::time::ExactSeconds::fromNormalized(exactArrival.wholeSeconds, arrivalFractionFloorEighth, 8U),
        .durationSeconds = simulation::time::ExactSeconds{1U, 8U},
    };
    const auto fractionalPlanetaryCommit =
        simulation::columnImpacts::evolveColumnImpacts(*committedColumns, fractionalCommitInterval);
    if (!fractionalPlanetaryCommit || fractionalPlanetaryCommit->incomingBolideCount != 1U ||
        committedColumns->impactCraters.macroCraters.size() != 1U ||
        committedColumns->impactCraters.elapsedBombardmentWholeSeconds != exactArrival.wholeSeconds ||
        !(committedColumns->impactCraters.elapsedBombardmentFractionalSeconds > exactArrival.fractionalSeconds)) {
        std::fprintf(
            stderr, "[FAIL] UnifiedSurfaceReliefTests: fractional-second [N+0.250, N+0.375) planetary commit failed\n");
        return false;
    }

    auto committedSample = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
    committedSample->columns = committedColumns;
    planetRun::Snapshot committedSnapshot = baseSnapshot;
    committedSnapshot.sample = committedSample;

    const auto watchedPreviousRelief =
        surfaceExplorer::attachLiveBolideCraterLedger(craterRelief, liveSystem.craterLedger);
    const auto watchedPostCommitRelief =
        surfaceExplorer::prepareSurfaceRelief(committedSnapshot, watchedPreviousRelief);
    const auto unwatchedPostCommitRelief = surfaceExplorer::prepareSurfaceRelief(committedSnapshot);
    const double watchedElevationAtCenter =
        surfaceExplorer::sampleSurfaceReliefElevationMeters(*watchedPostCommitRelief, observerDirection);
    const double unwatchedElevationAtCenter =
        surfaceExplorer::sampleSurfaceReliefElevationMeters(*unwatchedPostCommitRelief, observerDirection);
    const double watchedElevationAtEjecta =
        surfaceExplorer::sampleSurfaceReliefElevationMeters(*watchedPostCommitRelief, landedVoxelDirection);
    const double unwatchedElevationAtEjecta =
        surfaceExplorer::sampleSurfaceReliefElevationMeters(*unwatchedPostCommitRelief, landedVoxelDirection);
    const std::size_t watchedLiveCratersAfterFractionalCommit =
        (watchedPostCommitRelief && watchedPostCommitRelief->liveBolideCraters)
            ? watchedPostCommitRelief->liveBolideCraters->craters.size()
            : 0U;
    const std::size_t watchedDepositedPatchesAfterFractionalCommit =
        (watchedPostCommitRelief && watchedPostCommitRelief->liveBolideCraters)
            ? watchedPostCommitRelief->liveBolideCraters->depositedVoxelPatches.size()
            : 0U;
    const double fullProjectileVolume = hundredMillionYearEvent.projectileMassKilograms /
                                        std::max(hundredMillionYearEvent.projectileDensityKilogramsPerCubicMeter, 1.0);
    if (maximumSimultaneousMacroIncoming != 1U || macroDeliveryCount != 1U || craterCountBeforeRetire != 1U ||
        watchedLiveCratersAfterFractionalCommit != 0U || watchedDepositedPatchesAfterFractionalCommit != 0U ||
        std::abs(watchedElevationAtCenter - unwatchedElevationAtCenter) > 1.0e-9 ||
        std::abs(watchedElevationAtEjecta - unwatchedElevationAtEjecta) > 1.0e-9 ||
        std::abs(deliveredShockThermalEnergyJoules - expectedSharedResponse.shockThermalEnergyJoules) >
            1.0e-9 * std::max(expectedSharedResponse.shockThermalEnergyJoules, 1.0) ||
        std::abs(deliveredCraterEditShockEnergyJoules - expectedSharedResponse.shockThermalEnergyJoules) >
            1.0e-9 * std::max(expectedSharedResponse.shockThermalEnergyJoules, 1.0) ||
        std::abs(deliveredAccretedVolumeCubicMeters - expectedSharedResponse.accretedVolumeCubicMeters) >
            1.0e-9 * std::max(expectedSharedResponse.accretedVolumeCubicMeters, 1.0) ||
        !(deliveredAccretedVolumeCubicMeters < fullProjectileVolume)) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: 100 Myr fractional handoff/ejecta/response parity mismatch "
                     "(maxActive=%zu deliveries=%zu cratersBefore=%zu cratersAfter=%zu patchesAfter=%zu "
                     "centerDiff=%.6f m ejectaDiff=%.6f m)\n",
                     maximumSimultaneousMacroIncoming, macroDeliveryCount, craterCountBeforeRetire,
                     watchedLiveCratersAfterFractionalCommit, watchedDepositedPatchesAfterFractionalCommit,
                     std::abs(watchedElevationAtCenter - unwatchedElevationAtCenter),
                     std::abs(watchedElevationAtEjecta - unwatchedElevationAtEjecta));
        return false;
    }

    // Verify authoritative diagnostics readback exposes external bolide linear & angular momentum separately from
    // resolved material motion in both PlanetMaterialTotals and EndpointBalance.
    auto bolideAfterColumns = *baseSnapshot.sample->columns;
    const auto bolideApplied = simulation::columnImpacts::applyIncomingColumnBolides(
        bolideAfterColumns, simulation::time::PhysicalInterval{
                                .beginSeconds = simulation::time::ExactSeconds{0},
                                .durationSeconds = simulation::time::ExactSeconds{static_cast<std::int64_t>(
                                    500.0 * simulation::chronology::secondsPerJulianYear)},
                            });
    if (!bolideApplied || bolideApplied->incomingBolideCount == 0U) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: expected bolide delivery for momentum readback check\n");
        return false;
    }
    const auto materialTotals = planetDiagnostics::readPlanetMaterialTotals(bolideAfterColumns);
    const auto endpointBalance =
        planetInterval::compareMaterialEndpoints(*baseSnapshot.sample->columns, bolideAfterColumns);
    const double expectedLinearMagnitude =
        core::computeVectorLength(bolideAfterColumns.bolideLedger.deliveredLinearMomentumKilogramMetersPerSecond);
    const double expectedAngularMagnitude = core::computeVectorLength(
        bolideAfterColumns.bolideLedger.deliveredAngularMomentumKilogramMetersSquaredPerSecond);
    if (!materialTotals || !endpointBalance || !(expectedLinearMagnitude > 0.0) || !(expectedAngularMagnitude > 0.0) ||
        core::computeVectorLength(materialTotals->momentumKilogramMetersPerSecond) != 0.0 ||
        core::computeVectorLength(endpointBalance->linearMomentumKilogramMetersPerSecond) != 0.0 ||
        core::computeVectorLength(core::subtractVectors(
            materialTotals->externalLinearMomentumKilogramMetersPerSecond,
            bolideAfterColumns.bolideLedger.deliveredLinearMomentumKilogramMetersPerSecond)) > 1.0e-6 ||
        core::computeVectorLength(core::subtractVectors(
            endpointBalance->externalAngularMomentumKilogramMetersSquaredPerSecond,
            bolideAfterColumns.bolideLedger.deliveredAngularMomentumKilogramMetersSquaredPerSecond)) > 1.0e-3) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: external bolide linear/angular momentum readback mismatch\n");
        return false;
    }
    return true;
}

} // namespace

bool checkUnifiedSurfaceRelief() {
    core::WorkQueue workQueue(2U);
    planetRun::Configuration configuration{};
    configuration.seed = 42U;
    configuration.surfaceRefinements = 2U;
    configuration.stepCount = 4568U;
    configuration.targetStep = 0U;

    const auto snapshot = planetRun::PlanetModel::initialize(configuration, 1U, std::stop_token{}, workQueue);
    if (!snapshot || !*snapshot) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: PlanetModel::initialize failed\n");
        return false;
    }

    const auto relief = surfaceExplorer::prepareSurfaceRelief(**snapshot);
    if (!relief || !relief->planetaryCells ||
        !surfaceExplorer::hasValidPlanetarySurfaceRelief(*relief->planetaryCells)) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: prepareSurfaceRelief produced invalid relief\n");
        return false;
    }
    if (relief->planetaryCells->cellColumns.size() != 162U) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: expected 162 Voronoi relief columns\n");
        return false;
    }

    // Reusing the same snapshot must hit the immutable cache cleanly.
    const auto cachedRelief = surfaceExplorer::prepareSurfaceRelief(**snapshot, relief);
    if (cachedRelief.get() != relief.get()) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: prepareSurfaceRelief did not reuse cached relief\n");
        return false;
    }

    const double sampleA = surfaceExplorer::sampleSurfaceReliefElevationMeters(*relief, glm::dvec3{1.0, 0.0, 0.0});
    const double sampleB = surfaceExplorer::sampleSurfaceReliefElevationMeters(*relief, glm::dvec3{1.0, 0.0, 0.0});
    if (!std::isfinite(sampleA) || sampleA != sampleB) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: non-deterministic elevation sampling\n");
        return false;
    }
    return checkImpactCraterSamplerParityAndReconciliation(**snapshot);
}

} // namespace derivean::engine::test
