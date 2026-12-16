#include "chronology/constant/JulianTime.hpp"
#include "crustal-impacts/fn/EvolveCrustalImpacts.hpp"
#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/fn/EvolveCrustalSurface.hpp"
#include "crustal-surface/fn/EvolveSurfaceFluidTransport.hpp"
#include "crustal-surface/fn/InitializeCrustalSurface.hpp"
#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "planet-archive/fn/ArchiveCrustalSurface.hpp"
#include "planet-archive/fn/ArchiveTectonicSurface.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "planet-restoration/fn/PlanetRestoration.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "thermal-evolution/fn/EvaluateSurfaceLidBalance.hpp"
#include "thermal-evolution/fn/EvolveThermalState.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "voronoi-sphere/constant/PlanetaryGridResolution.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <vector>

namespace derivean::engine::test {
namespace {

bool requireArchiveCondition(bool condition, const char* message) {
    if (!condition) {
        std::fprintf(stderr, "Planet archive continuation | %s\n", message);
    }
    return condition;
}

bool checkTectonicSurfaceLedgerRoundTripAndBackwardCompat() {
    constexpr std::uint32_t columnCount = 12U;
    simulation::crustalTectonics::TectonicSurfaceState original{};
    original.revision = 42U;
    original.columns.resize(columnCount);
    for (std::uint32_t index = 0U; index < columnCount; ++index) {
        original.columns[index] = simulation::crustalTectonics::TectonicColumnDiagnostics{
            .faultRegime = static_cast<simulation::crustalTectonics::FaultRegime>(index % 4U),
            .faultDipRadians = 0.5 + 0.01 * static_cast<double>(index),
            .faultStrikeDirectionUnit = {1.0, 0.0, 0.0},
            .horizontalDivergencePerSecond = 1.0e-15,
            .shearStrainRatePerSecond = 2.0e-15,
            .deviatoricStressPascals = 3.5e7,
            .yieldStressPascals = 5.0e7,
            .brittleDuctileTransitionDepthMeters = 18000.0,
            .volcanicEruptionRateMetersPerSecond = 1.0e-12,
            .convectiveHeatFluxWattsPerSquareMeter = 0.08,
        };
    }
    original.ledger.pressureSolverIterations = 19U;
    original.ledger.peakMountainToRiftReliefMeters = 259.18;
    original.ledger.coarseSurfaceReliefMeters = 163549.14;
    original.ledger.crustalSurfaceReliefMeters = 259.18;
    original.ledger.uncondensedVolatileVolumeCubicMeters = 2.680e15;
    original.ledger.delaminatedCrustVolumeCubicMeters = 4.125e13;
    original.ledger.delaminatedCrustMassKilograms = 1.44375e17;
    original.ledger.thermallyAblatedCrustVolumeCubicMeters = 9.75e12;
    original.ledger.thermallyAblatedCrustMassKilograms = 2.87625e16;

    auto encoded = planetArchive::encodeTectonicSurfaceState(original);
    if (!requireArchiveCondition(encoded.has_value(), "encodeTectonicSurfaceState succeeds")) {
        return false;
    }
    auto decoded = planetArchive::decodeTectonicSurfaceState(*encoded, columnCount);
    if (!requireArchiveCondition(decoded.has_value() && *decoded == original,
                                 "all 7 extended TectonicsLedger fields survive encode/decode bitwise identically")) {
        return false;
    }

    // Legacy backward compatibility: strip the trailing 7 doubles (56 bytes) and verify decode succeeds with 0.0s.
    constexpr std::size_t extendedBytes = sizeof(double) * 7U;
    if (!requireArchiveCondition(encoded->size() > extendedBytes, "encoded tectonic buffer includes extended ledger")) {
        return false;
    }
    const std::span<const std::byte> legacySlice(encoded->data(), encoded->size() - extendedBytes);
    auto decodedLegacy = planetArchive::decodeTectonicSurfaceState(legacySlice, columnCount);
    if (!requireArchiveCondition(decodedLegacy.has_value() && decodedLegacy->ledger.pressureSolverIterations == 19U &&
                                     decodedLegacy->ledger.coarseSurfaceReliefMeters == 0.0 &&
                                     decodedLegacy->ledger.crustalSurfaceReliefMeters == 0.0 &&
                                     decodedLegacy->ledger.uncondensedVolatileVolumeCubicMeters == 0.0 &&
                                     decodedLegacy->ledger.delaminatedCrustVolumeCubicMeters == 0.0 &&
                                     decodedLegacy->ledger.delaminatedCrustMassKilograms == 0.0 &&
                                     decodedLegacy->ledger.thermallyAblatedCrustVolumeCubicMeters == 0.0 &&
                                     decodedLegacy->ledger.thermallyAblatedCrustMassKilograms == 0.0,
                                 "legacy tectonic surface archive without 7 new fields decodes cleanly")) {
        return false;
    }
    return true;
}

bool checkCrustalSurfaceMultiSpeciesRoundTripAndRestoration() {
    namespace crustal = simulation::crustalSurface;
    namespace thermo = simulation::thermodynamics;

    simulation::planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 42U;
    initializationConfiguration.subdivisionLevel = 2U;
    initializationConfiguration.radialLayerCount = 8U;
    initializationConfiguration.potentialTemperatureKelvin = 1650.0;
    auto initialized = simulation::planetInitialization::initializePlanet(initializationConfiguration);
    if (!requireArchiveCondition(initialized.has_value(), "archive test planet initializes")) {
        return false;
    }

    const auto& fields = *initialized->matter->fields;
    const auto laws = thermo::defaultComponentLaws();
    const auto lookup = crustal::buildSpeciesPropertyLookup(laws);
    const std::vector<double> coolSkins(fields.grid->totalCellCount, 260.0);
    auto surfaceResult = crustal::initializeCrustalSurface(fields, initialized->material, laws, coolSkins);
    if (!requireArchiveCondition(surfaceResult.has_value(), "archive test crustal surface initializes")) {
        return false;
    }

    auto state = std::move(*surfaceResult);
    // Cell 0: 3-species rock mixture (basalt + felsic + forsterite) in lowerCrust.
    const std::array<crustal::SpeciesThicknessContribution, 3> rockTrio{{
        {.speciesKey = static_cast<std::uint8_t>(thermo::basaltComponent), .thicknessMeters = 450.0},
        {.speciesKey = static_cast<std::uint8_t>(thermo::felsicComponent), .thicknessMeters = 350.0},
        {.speciesKey = static_cast<std::uint8_t>(thermo::forsteriteComponent), .thicknessMeters = 200.0},
    }};
    crustal::mixLayerMultiSpeciesComposition(state, crustal::lowerCrustLayerIndex, 0U, 0.0, rockTrio);

    // Cell 1: trace sulfur beneath massive basalt + felsic deposit in surfaceCap + residual heat flux for EOS check.
    const std::array<crustal::SpeciesThicknessContribution, 3> sulfurCapMix{{
        {.speciesKey = static_cast<std::uint8_t>(thermo::basaltComponent), .thicknessMeters = 1200.0},
        {.speciesKey = static_cast<std::uint8_t>(thermo::felsicComponent), .thicknessMeters = 700.0},
        {.speciesKey = static_cast<std::uint8_t>(thermo::sulfurComponent), .thicknessMeters = 0.5},
    }};
    crustal::mixLayerMultiSpeciesComposition(state, crustal::surfaceCapLayerIndex, 1U, 0.0, sulfurCapMix);
    // Cell 2: pure iron cap with large residual flux so EOS emissivity (0.45) differs starkly from 0.92 fallback!
    const std::array<crustal::SpeciesThicknessContribution, 1> ironCap{{
        {.speciesKey = static_cast<std::uint8_t>(thermo::ironComponent), .thicknessMeters = 25.0},
    }};
    crustal::mixLayerMultiSpeciesComposition(state, crustal::surfaceCapLayerIndex, 2U, 0.0, ironCap);
    state.surfaceFluidHeatFluxWattsPerSquareMeter[2U] = 10000.0F;
    state.emplacedSurfaceFluidThicknessMeters[2U] = 25.0F;

    auto encodedCrust = planetArchive::encodeCrustalSurfaceState(state);
    if (!requireArchiveCondition(encodedCrust.has_value(), "encodeCrustalSurfaceState succeeds")) {
        return false;
    }
    auto decodedCrust = planetArchive::decodeCrustalSurfaceState(*encodedCrust, fields.grid->subdivisionLevel);
    if (!requireArchiveCondition(decodedCrust.has_value() && *decodedCrust == state,
                                 "3-species + sulfur CrustalSurfaceState survives encode/decode bitwise identically")) {
        return false;
    }

    // Verify exact sulfur and forsterite readback from decoded state.
    std::array<crustal::SpeciesThicknessContribution, crustal::maximumIndexedSpeciesKey> entries{};
    const std::uint32_t lowerCount =
        crustal::readLayerSpeciesThicknesses(*decodedCrust, crustal::lowerCrustLayerIndex, 0U, entries);
    double decodedForsterite = 0.0;
    for (std::uint32_t entryIndex = 0U; entryIndex < lowerCount; ++entryIndex) {
        if (entries[entryIndex].speciesKey == thermo::forsteriteComponent) {
            decodedForsterite = entries[entryIndex].thicknessMeters;
        }
    }
    const std::uint32_t capCount =
        crustal::readLayerSpeciesThicknesses(*decodedCrust, crustal::surfaceCapLayerIndex, 1U, entries);
    double decodedSulfur = 0.0;
    for (std::uint32_t entryIndex = 0U; entryIndex < capCount; ++entryIndex) {
        if (entries[entryIndex].speciesKey == thermo::sulfurComponent) {
            decodedSulfur = entries[entryIndex].thicknessMeters;
        }
    }
    if (!requireArchiveCondition(std::abs(decodedForsterite - 200.0) < 1.0e-4 && std::abs(decodedSulfur - 0.5) < 1.0e-5,
                                 "decoded 2D layers retain exact forsterite (200 m) and sulfur (0.5 m) thicknesses")) {
        return false;
    }

    // Clean-slate canonical format: archives missing "CMSP" or missing "CMOB" must be rejected cleanly.
    std::size_t multiSpeciesSignatureOffset = encodedCrust->size();
    std::size_t pendingMobileSignatureOffset = encodedCrust->size();
    for (std::size_t offset = 0U; offset + 4U <= encodedCrust->size(); ++offset) {
        if (multiSpeciesSignatureOffset == encodedCrust->size() && (*encodedCrust)[offset] == std::byte{'C'} &&
            (*encodedCrust)[offset + 1U] == std::byte{'M'} && (*encodedCrust)[offset + 2U] == std::byte{'S'} &&
            (*encodedCrust)[offset + 3U] == std::byte{'P'}) {
            multiSpeciesSignatureOffset = offset;
        }
        if (pendingMobileSignatureOffset == encodedCrust->size() && (*encodedCrust)[offset] == std::byte{'C'} &&
            (*encodedCrust)[offset + 1U] == std::byte{'M'} && (*encodedCrust)[offset + 2U] == std::byte{'O'} &&
            (*encodedCrust)[offset + 3U] == std::byte{'B'}) {
            pendingMobileSignatureOffset = offset;
        }
    }
    if (!requireArchiveCondition(multiSpeciesSignatureOffset < pendingMobileSignatureOffset &&
                                     pendingMobileSignatureOffset < encodedCrust->size(),
                                 "encoded crustal buffer contains canonical CMSP and CMOB sections")) {
        return false;
    }
    auto decodedMissingMultiSpecies = planetArchive::decodeCrustalSurfaceState(
        std::span<const std::byte>(encodedCrust->data(), multiSpeciesSignatureOffset), fields.grid->subdivisionLevel);
    auto decodedMissingPendingMobile = planetArchive::decodeCrustalSurfaceState(
        std::span<const std::byte>(encodedCrust->data(), pendingMobileSignatureOffset), fields.grid->subdivisionLevel);
    if (!requireArchiveCondition(!decodedMissingMultiSpecies.has_value() && !decodedMissingPendingMobile.has_value(),
                                 "clean-slate crustal decoder rejects truncated archives missing CMSP or CMOB")) {
        return false;
    }

    // Full PlanetRestoration::encode / decode round-trip verifying P2 #3 ledger + P1 #2 sulfur + P3 #5 EOS emissivity!
    const auto thermalConfiguration = simulation::thermalEvolution::makeDefaultThermalStepConfiguration();
    auto expectedColumnSkins = simulation::thermalEvolution::computeColumnRadiatingSurfaceTemperaturesKelvin(
        fields, initialized->material, laws, simulation::time::ExactSeconds{0}, thermalConfiguration);
    auto expectedSurfaceWithLookup = state;
    static_cast<void>(crustal::refreshSurfaceSkinTemperaturesAndAggregateColumns(expectedColumnSkins,
                                                                                 expectedSurfaceWithLookup, &lookup));
    auto fallbackSurfaceNoLookup = state;
    static_cast<void>(crustal::refreshSurfaceSkinTemperaturesAndAggregateColumns(expectedColumnSkins,
                                                                                 fallbackSurfaceNoLookup, nullptr));

    auto sharedTectonic = std::make_shared<simulation::crustalTectonics::TectonicSurfaceState>();
    sharedTectonic->revision = fields.revision;
    sharedTectonic->columns.resize(fields.grid->totalCellCount);
    sharedTectonic->ledger.coarseSurfaceReliefMeters = 163549.14;
    sharedTectonic->ledger.crustalSurfaceReliefMeters = 259.18;
    sharedTectonic->ledger.uncondensedVolatileVolumeCubicMeters = 2.68e15;
    sharedTectonic->ledger.delaminatedCrustVolumeCubicMeters = 1.23e13;
    sharedTectonic->ledger.delaminatedCrustMassKilograms = 4.305e16;
    sharedTectonic->ledger.thermallyAblatedCrustVolumeCubicMeters = 4.56e12;
    sharedTectonic->ledger.thermallyAblatedCrustMassKilograms = 1.3452e16;

    auto initialSampleTime = simulation::time::deepTimeBoundary(0U, 100U);
    if (!requireArchiveCondition(initialSampleTime.has_value(), "deepTimeBoundary creates valid SampleTime")) {
        return false;
    }
    auto sharedCrust = std::make_shared<const crustal::CrustalSurfaceState>(expectedSurfaceWithLookup);
    planetRun::ProductionContinuation continuation{};
    continuation.crustalSurface = sharedCrust;
    auto sample = std::make_shared<const planetRun::PlanetSampleStore::Sample>(planetRun::PlanetSampleStore::Sample{
        .matter = initialized->matter,
        .time = *initialSampleTime,
        .continuation = continuation,
    });
    planetRun::Configuration runConfiguration{};
    runConfiguration.seed = initializationConfiguration.seed;
    runConfiguration.surfaceRefinements = initializationConfiguration.subdivisionLevel;
    runConfiguration.mixingAmplitude = initializationConfiguration.mixingAmplitude;
    runConfiguration.massKilograms = initializationConfiguration.massKilograms;
    runConfiguration.ironMassFraction = initializationConfiguration.ironMassFraction;
    runConfiguration.potentialTemperatureKelvin = initializationConfiguration.potentialTemperatureKelvin;

    auto snapshot = std::make_shared<const planetRun::Snapshot>(
        7U, sample, initialized->material, initialized->mechanics, initialized->matter->reference, 1U, std::nullopt,
        sharedTectonic, sharedCrust, std::make_shared<const std::vector<double>>(expectedColumnSkins),
        initializationConfiguration.seed);
    planetRun::Status status{};
    status.runIdentity = 7U;
    status.configuration = runConfiguration;
    status.snapshot = snapshot;

    auto archiveBytes = planetRestoration::encode(status);
    if (!archiveBytes) {
        std::fprintf(stderr, "Planet archive continuation | encode error: %s\n", archiveBytes.error().c_str());
        return false;
    }
    auto restored = planetRestoration::decode(*archiveBytes, 1U, 4U);
    if (!restored) {
        std::fprintf(stderr, "Planet archive continuation | decode error: %s\n", restored.error().c_str());
        return false;
    }
    if (!requireArchiveCondition(restored->snapshot && restored->snapshot->tectonicSurface &&
                                     restored->snapshot->crustalSurface,
                                 "planetRestoration::decode restores tectonic and crustal surface continuations")) {
        return false;
    }

    const auto& restoredLedger = restored->snapshot->tectonicSurface->ledger;
    const auto& restoredSurface = *restored->snapshot->crustalSurface;
    const float expectedIronSkin = expectedSurfaceWithLookup.surfaceSkinTemperatureKelvin[2U];
    const float fallbackIronSkin = fallbackSurfaceNoLookup.surfaceSkinTemperatureKelvin[2U];
    const float restoredIronSkin = restoredSurface.surfaceSkinTemperatureKelvin[2U];
    if (!requireArchiveCondition(restoredLedger == sharedTectonic->ledger,
                                 "planetRestoration preserves all 7 extended TectonicsLedger fields") ||
        !requireArchiveCondition(restoredSurface == expectedSurfaceWithLookup,
                                 "planetRestoration preserves full multi-species stratigraphy AND EOS skin "
                                 "temperatures identically") ||
        !requireArchiveCondition(std::abs(expectedIronSkin - fallbackIronSkin) > 50.0F &&
                                     restoredIronSkin == expectedIronSkin,
                                 "planetRestoration uses exact EOS emissivity instead of 0.92 fallback")) {
        return false;
    }

    // Pause mid-flight (limit = 4) -> archive save/load via both PlanetArchive and PlanetRestoration -> resume (limit =
    // 96): verify exact bit-identical pending mobile fluid restoration, < 1e-12 conservation, and convergence to
    // reference.
    const auto hierarchy = simulation::sphericalMultigrid::acquireSphericalGridHierarchy(state.subdivisionLevel);
    const auto mapping = simulation::sphericalMultigrid::acquireMantleToSurfaceGridMapping(state.mantleSubdivisionLevel,
                                                                                           state.subdivisionLevel);
    if (!requireArchiveCondition(hierarchy && mapping && !hierarchy->gridsByLevel.empty(),
                                 "archive pause-resume test acquires L_surface grid and mapping")) {
        return false;
    }
    const auto& surfaceGrid = *hierarchy->gridsByLevel.back();
    const auto* basalt = lookup.equations[thermo::basaltComponent];
    const auto* felsic = lookup.equations[thermo::felsicComponent];
    if (!requireArchiveCondition(basalt != nullptr && felsic != nullptr,
                                 "archive pause-resume test resolves basalt and felsic EOS")) {
        return false;
    }
    const std::uint32_t surfaceCellCount = surfaceGrid.totalCellCount;
    const std::vector<double> gravity(surfaceCellCount, 9.81);
    const double stepDurationSeconds = 0.5e6 * simulation::chronology::secondsPerJulianYear;
    const double radiusSquared = state.planetRadiusMeters * state.planetRadiusMeters;

    auto baseSurface = *crustal::initializeCrustalSurface(fields, initialized->material, laws, expectedColumnSkins);
    for (std::uint32_t cellIndex = 0U; cellIndex < surfaceCellCount; ++cellIndex) {
        baseSurface.layerThicknessMeters[crustal::surfaceCapLayerIndex][cellIndex] = 0.0F;
        baseSurface.emplacedSurfaceFluidThicknessMeters[cellIndex] = 0.0F;
        baseSurface.surfaceFluidHeatFluxWattsPerSquareMeter[cellIndex] = 0.0F;
    }
    baseSurface.layerMultiSpeciesInventories[crustal::surfaceCapLayerIndex] = {};
    static_cast<void>(
        crustal::refreshSurfaceSkinTemperaturesAndAggregateColumns(expectedColumnSkins, baseSurface, &lookup));

    crustal::SurfaceFluidSourceRecord mixedSource{};
    mixedSource.mantleColumnIndex = 0U;
    mixedSource.dominantFluidComponent = thermo::basaltComponent;
    mixedSource.emergingFluidVolumeCubicMeters = 1.0e16;
    mixedSource.sourceFluidTemperatureKelvin = 1850.0;
    mixedSource.solidusTemperatureKelvin = basalt->solidus.referenceTemperatureKelvin;
    mixedSource.liquidusTemperatureKelvin = basalt->solidus.referenceTemperatureKelvin + basalt->meltingBandKelvin;
    mixedSource.fluidDensityKilogramsPerCubicMeter = basalt->referenceDensityKilogramsPerCubicMeter;
    mixedSource.liquidViscosityPascalSeconds = basalt->liquidViscosityPascalSeconds;
    mixedSource.specificHeatCapacityJoulesPerKilogramKelvin = basalt->specificHeatCapacityJoulesPerKilogramKelvin;
    mixedSource.latentHeatOfFusionJoulesPerKilogram = basalt->latentHeatOfFusionJoulesPerKilogram;
    mixedSource.thermalEmissivity = basalt->surfaceThermalEmissivity;
    mixedSource.remainingCoolingDurationSeconds = stepDurationSeconds;
    mixedSource.refractorySpeciesCount = 2U;
    mixedSource.refractorySpecies[0U] = {
        .speciesKey = static_cast<std::uint8_t>(thermo::basaltComponent),
        .volumeFraction = 0.65,
    };
    mixedSource.refractorySpecies[1U] = {
        .speciesKey = static_cast<std::uint8_t>(thermo::felsicComponent),
        .volumeFraction = 0.35,
    };

    auto referenceSurface = baseSurface;
    crustal::CrustalSurfaceConfiguration referenceConfiguration{};
    referenceConfiguration.maximumSurfaceFluidTransportSubsteps = 96U;
    const auto referenceSummary =
        crustal::evolveSurfaceFluidTransport(surfaceGrid, *mapping, lookup, std::span{&mixedSource, 1U}, gravity,
                                             stepDurationSeconds, referenceConfiguration, referenceSurface, false);

    auto pausedSurface = baseSurface;
    crustal::CrustalSurfaceConfiguration pausedConfiguration{};
    pausedConfiguration.maximumSurfaceFluidTransportSubsteps = 4U;
    const auto pausedSummary =
        crustal::evolveSurfaceFluidTransport(surfaceGrid, *mapping, lookup, std::span{&mixedSource, 1U}, gravity,
                                             stepDurationSeconds, pausedConfiguration, pausedSurface, false);
    if (!requireArchiveCondition(!pausedSurface.pendingMobileSurfaceFluid.cells.empty() &&
                                     pausedSummary.unfinishedMobileFluidVolumeCubicMeters > 0.0 &&
                                     pausedSummary.relativeVolumeConservationError < 1.0e-12,
                                 "limit=4 produces persisted multi-species pending mobile fluid with <1e-12 error")) {
        return false;
    }

    auto encodedPaused = planetArchive::encodeCrustalSurfaceState(pausedSurface);
    if (!requireArchiveCondition(encodedPaused.has_value(), "encodeCrustalSurfaceState encodes pending mobile fluid")) {
        return false;
    }
    auto decodedPaused = planetArchive::decodeCrustalSurfaceState(*encodedPaused, fields.grid->subdivisionLevel);
    if (!requireArchiveCondition(decodedPaused.has_value() && *decodedPaused == pausedSurface,
                                 "decodeCrustalSurfaceState restores pending mobile fluid bitwise identically")) {
        return false;
    }

    // Round-trip paused state through full PlanetRestoration::encode / decode as well.
    auto pausedSharedCrust = std::make_shared<const crustal::CrustalSurfaceState>(pausedSurface);
    planetRun::ProductionContinuation pausedContinuation{};
    pausedContinuation.crustalSurface = pausedSharedCrust;
    auto pausedSample =
        std::make_shared<const planetRun::PlanetSampleStore::Sample>(planetRun::PlanetSampleStore::Sample{
            .matter = initialized->matter,
            .time = *initialSampleTime,
            .continuation = pausedContinuation,
        });
    auto pausedSnapshot = std::make_shared<const planetRun::Snapshot>(
        8U, pausedSample, initialized->material, initialized->mechanics, initialized->matter->reference, 1U,
        std::nullopt, sharedTectonic, pausedSharedCrust,
        std::make_shared<const std::vector<double>>(expectedColumnSkins), initializationConfiguration.seed);
    planetRun::Status pausedStatus{};
    pausedStatus.runIdentity = 8U;
    pausedStatus.configuration = runConfiguration;
    pausedStatus.snapshot = pausedSnapshot;

    auto pausedArchiveBytes = planetRestoration::encode(pausedStatus);
    if (!requireArchiveCondition(pausedArchiveBytes.has_value(),
                                 "planetRestoration::encode succeeds with pending mobile fluid")) {
        return false;
    }
    auto restoredPaused = planetRestoration::decode(*pausedArchiveBytes, 1U, 4U);
    if (!requireArchiveCondition(restoredPaused.has_value() && restoredPaused->snapshot &&
                                     restoredPaused->snapshot->crustalSurface &&
                                     restoredPaused->snapshot->crustalSurface->pendingMobileSurfaceFluid ==
                                         pausedSurface.pendingMobileSurfaceFluid,
                                 "planetRestoration::decode restores pending mobile fluid bitwise identically")) {
        return false;
    }

    auto resumedSurface = *restoredPaused->snapshot->crustalSurface;
    const auto resumedSummary = crustal::evolveSurfaceFluidTransport(
        surfaceGrid, *mapping, lookup, {}, gravity, stepDurationSeconds, referenceConfiguration, resumedSurface, false);

    double basaltVolume = 0.0;
    double felsicVolume = 0.0;
    double maximumDifferenceFromReferenceMeters = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < surfaceCellCount; ++cellIndex) {
        const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        const std::uint32_t speciesCount =
            crustal::readLayerSpeciesThicknesses(resumedSurface, crustal::surfaceCapLayerIndex, cellIndex, entries);
        for (std::uint32_t entryIndex = 0U; entryIndex < speciesCount; ++entryIndex) {
            if (entries[entryIndex].speciesKey == thermo::basaltComponent) {
                basaltVolume += entries[entryIndex].thicknessMeters * cellArea;
            } else if (entries[entryIndex].speciesKey == thermo::felsicComponent) {
                felsicVolume += entries[entryIndex].thicknessMeters * cellArea;
            }
        }
        maximumDifferenceFromReferenceMeters =
            std::max(maximumDifferenceFromReferenceMeters,
                     std::abs(static_cast<double>(resumedSurface.emplacedSurfaceFluidThicknessMeters[cellIndex]) -
                              static_cast<double>(referenceSurface.emplacedSurfaceFluidThicknessMeters[cellIndex])));
    }
    const double expectedBasalt = 0.65 * mixedSource.emergingFluidVolumeCubicMeters;
    const double expectedFelsic = 0.35 * mixedSource.emergingFluidVolumeCubicMeters;
    const double cumulativeVolumeError = std::abs((pausedSummary.totalEmplacedFluidVolumeCubicMeters +
                                                   resumedSummary.totalEmplacedFluidVolumeCubicMeters) -
                                                  mixedSource.emergingFluidVolumeCubicMeters) /
                                         mixedSource.emergingFluidVolumeCubicMeters;
    return requireArchiveCondition(
        referenceSummary.relativeVolumeConservationError < 1.0e-12 &&
            resumedSurface.pendingMobileSurfaceFluid.cells.empty() &&
            resumedSummary.unfinishedMobileFluidVolumeCubicMeters == 0.0 &&
            resumedSummary.relativeVolumeConservationError < 1.0e-12 && cumulativeVolumeError < 1.0e-12 &&
            std::abs(basaltVolume - expectedBasalt) / expectedBasalt < 1.0e-5 &&
            std::abs(felsicVolume - expectedFelsic) / expectedFelsic < 1.0e-5 &&
            maximumDifferenceFromReferenceMeters < 1.0e-3,
        "resuming archive-restored pending mobile fluid completes with <1e-12 conservation, exact basalt+felsic "
        "conservation, and matches uninterrupted reference");
}

} // namespace

bool checkPlanetArchiveContinuation() {
    const bool passed = checkTectonicSurfaceLedgerRoundTripAndBackwardCompat() &&
                        checkCrustalSurfaceMultiSpeciesRoundTripAndRestoration();
    if (passed) {
        std::puts("4G-3d3 | archive TectonicsLedger, clean-slate multi-species + pending mobile fluid save/load/"
                  "resume PASS");
    }
    return passed;
}

} // namespace derivean::engine::test
