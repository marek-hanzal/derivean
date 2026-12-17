#include "chronology/constant/JulianTime.hpp"
#include "crustal-impacts/fn/EvolveCrustalImpacts.hpp"
#include "crustal-impacts/fn/GenerateBolideImpactStream.hpp"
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

bool checkTectonicSurfaceLedgerRoundTrip() {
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

    // Clean-slate canonical format: truncated tectonic buffers missing ledger fields must be rejected cleanly.
    constexpr std::size_t truncatedBytes = sizeof(double) * 7U;
    if (!requireArchiveCondition(encoded->size() > truncatedBytes, "encoded tectonic buffer includes full ledger")) {
        return false;
    }
    const std::span<const std::byte> truncatedSlice(encoded->data(), encoded->size() - truncatedBytes);
    auto decodedTruncated = planetArchive::decodeTectonicSurfaceState(truncatedSlice, columnCount);
    if (!requireArchiveCondition(!decodedTruncated.has_value(),
                                 "clean-slate tectonic surface decoder rejects truncated legacy ledger payload")) {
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
    state.thermalLithosphereThicknessMeters[0U] = 62500.0F;
    state.thermalLithosphereThicknessMeters[1U] = 4000.0F;
    state.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter[0U] = 1.85e7F;
    state.subductedSlabPullDirectionEast[0U] = 0.6F;
    state.subductedSlabPullDirectionNorth[0U] = 0.8F;

    // Populate material-bound Phase 4G-3e impact catalog fields (drifted origins, remelt generation, baked relief,
    // continuous burial ramp, macro crater, and bolide mass/energy totals) to verify canonical archive round-trip.
    state.impactCatalog.elapsedBombardmentSeconds = 5.0e5 * simulation::chronology::secondsPerJulianYear;
    state.impactCatalog.completedStepCount = 1U;
    state.impactCatalog.cumulativeBolideCount = 12U;
    state.impactCatalog.cumulativeImpactorAccretedMassKilograms = 4.25e15;
    state.impactCatalog.cumulativeImpactorDeliveredKineticEnergyJoules = 6.12e23;
    state.impactCatalog.cumulativeImpactMeltVolumeCubicMeters = 1.85e13;
    state.impactCatalog.cellImpactFluencePerSquareKilometer[0U] = 0.025F;
    state.impactCatalog.cellImpactBurialDepthMeters[0U] = 150.0F;
    state.impactCatalog.cellImpactBurialFluenceFloor[0U] = 0.010F;
    state.impactCatalog.cellImpactBurialFluenceCeiling[0U] = 0.020F;
    state.impactCatalog.cellImpactDegradation[0U] = 0.15F;
    state.impactCatalog.cellBakedImpactReliefMeters[0U] = -650.0F;
    state.impactCatalog.cellBakedImpactReliefMeters[1U] = 210.0F;
    state.impactCatalog.cellSurfaceGenerationId[1U] = 2U;
    state.impactCatalog.cellMaterialOriginX[0U] = 0.6F;
    state.impactCatalog.cellMaterialOriginY[0U] = 0.8F;
    state.impactCatalog.cellMaterialOriginZ[0U] = 0.0F;
    state.impactCatalog.macroCraters.push_back(simulation::crustalImpacts::ImpactCraterRecord{
        .centerDirectionX = 0.0F,
        .centerDirectionY = 1.0F,
        .centerDirectionZ = 0.0F,
        .rimRadiusMeters = 5'500.0F,
        .excavationDepthMeters = 920.0F,
        .rimHeightMeters = 240.0F,
        .centralUpliftHeightMeters = 160.0F,
        .burialFillMeters = 45.0F,
        .degradationFraction = 0.12F,
        .complexityBlend = 1.0F,
        .impactAngleRadians = 0.14F,
        .impactAzimuthRadians = 2.15F,
        .hostCellIndex = 0U,
    });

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

    // Clean-slate canonical format: archives missing "CMSP", "CMOB", or "CLTH" must be rejected cleanly.
    std::size_t multiSpeciesSignatureOffset = encodedCrust->size();
    std::size_t pendingMobileSignatureOffset = encodedCrust->size();
    std::size_t lithosphereSlabSignatureOffset = encodedCrust->size();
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
        if (lithosphereSlabSignatureOffset == encodedCrust->size() && (*encodedCrust)[offset] == std::byte{'C'} &&
            (*encodedCrust)[offset + 1U] == std::byte{'L'} && (*encodedCrust)[offset + 2U] == std::byte{'T'} &&
            (*encodedCrust)[offset + 3U] == std::byte{'H'}) {
            lithosphereSlabSignatureOffset = offset;
        }
    }
    if (!requireArchiveCondition(multiSpeciesSignatureOffset < pendingMobileSignatureOffset &&
                                     pendingMobileSignatureOffset < lithosphereSlabSignatureOffset &&
                                     lithosphereSlabSignatureOffset < encodedCrust->size(),
                                 "encoded crustal buffer contains canonical CMSP, CMOB, and CLTH sections")) {
        return false;
    }
    auto decodedMissingMultiSpecies = planetArchive::decodeCrustalSurfaceState(
        std::span<const std::byte>(encodedCrust->data(), multiSpeciesSignatureOffset), fields.grid->subdivisionLevel);
    auto decodedMissingPendingMobile = planetArchive::decodeCrustalSurfaceState(
        std::span<const std::byte>(encodedCrust->data(), pendingMobileSignatureOffset), fields.grid->subdivisionLevel);
    auto decodedMissingLithosphereSlab = planetArchive::decodeCrustalSurfaceState(
        std::span<const std::byte>(encodedCrust->data(), lithosphereSlabSignatureOffset),
        fields.grid->subdivisionLevel);
    if (!requireArchiveCondition(
            !decodedMissingMultiSpecies.has_value() && !decodedMissingPendingMobile.has_value() &&
                !decodedMissingLithosphereSlab.has_value(),
            "clean-slate crustal decoder rejects truncated archives missing CMSP, CMOB, or CLTH")) {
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

bool checkMidIntervalBolideArchiveContinuation() {
    namespace crustal = simulation::crustalSurface;
    namespace impacts = simulation::crustalImpacts;
    namespace thermo = simulation::thermodynamics;

    simulation::planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 97U;
    initializationConfiguration.subdivisionLevel = 2U;
    initializationConfiguration.radialLayerCount = 8U;
    initializationConfiguration.potentialTemperatureKelvin = 1650.0;
    auto initialized = simulation::planetInitialization::initializePlanet(initializationConfiguration);
    if (!requireArchiveCondition(initialized.has_value(), "mid-interval bolide archive planet initializes")) {
        return false;
    }

    const auto& fields = *initialized->matter->fields;
    const auto laws = thermo::defaultComponentLaws();
    const std::vector<double> coolSkins(fields.grid->totalCellCount, 280.0);
    auto surfaceResult = crustal::initializeCrustalSurface(fields, initialized->material, laws, coolSkins);
    if (!requireArchiveCondition(surfaceResult.has_value(), "mid-interval bolide archive surface initializes")) {
        return false;
    }
    const auto hierarchy =
        simulation::sphericalMultigrid::acquireSphericalGridHierarchy(surfaceResult->subdivisionLevel);
    if (!requireArchiveCondition(hierarchy && !hierarchy->gridsByLevel.empty(),
                                 "mid-interval bolide archive acquires surface grid")) {
        return false;
    }
    const auto& surfaceGrid = *hierarchy->gridsByLevel.back();
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const std::vector<float> skinTemperatures(cellCount, 280.0F);
    const std::vector<double> solidusTemperatures(cellCount, 1450.0);
    const std::vector<double> liquidusTemperatures(cellCount, 1650.0);
    const std::vector<double> gravityValues(cellCount, 9.81);
    const std::vector<double> targetDensities(cellCount, 2950.0);
    const std::vector<float> zeroFloatField(cellCount, 0.0F);
    const auto speciesCatalog = impacts::resolveBolideSpeciesCatalog(laws);
    const double oneMillionYearsSeconds = 1.0e6 * simulation::chronology::secondsPerJulianYear;
    const double halfMillionYearsSeconds = 0.5 * oneMillionYearsSeconds;

    auto buildInputs = [&](double stepDurationSeconds) {
        impacts::CrustalImpactEvolutionInputs inputs{};
        inputs.planetRadiusMeters = surfaceResult->planetRadiusMeters;
        inputs.stepDurationSeconds = stepDurationSeconds;
        inputs.escapeVelocityMetersPerSecond = 11'186.0;
        inputs.bolideSpeciesCatalog = speciesCatalog;
        inputs.surfaceSkinTemperatureKelvin = skinTemperatures;
        inputs.structuralCrustSolidusTemperatureKelvin = solidusTemperatures;
        inputs.structuralCrustLiquidusTemperatureKelvin = liquidusTemperatures;
        inputs.surfaceGravityMetersPerSecondSquared = gravityValues;
        inputs.targetRockDensityKilogramsPerCubicMeter = targetDensities;
        inputs.plateVelocityEastMetersPerSecond = zeroFloatField;
        inputs.plateVelocityNorthMetersPerSecond = zeroFloatField;
        inputs.strainRateInvariantPerSecond = zeroFloatField;
        inputs.plasticDamage = zeroFloatField;
        inputs.stepDepositedSurfaceFluidThicknessMeters = zeroFloatField;
        return inputs;
    };

    auto uninterruptedSurface = *surfaceResult;
    const auto fullSummary = impacts::evolveCrustalImpacts(surfaceGrid, buildInputs(oneMillionYearsSeconds),
                                                           uninterruptedSurface.impactCatalog);

    auto splitNoArchiveSurface = *surfaceResult;
    static_cast<void>(impacts::evolveCrustalImpacts(surfaceGrid, buildInputs(halfMillionYearsSeconds),
                                                    splitNoArchiveSurface.impactCatalog));
    auto encodedHalfway = planetArchive::encodeCrustalSurfaceState(splitNoArchiveSurface);
    if (!requireArchiveCondition(encodedHalfway.has_value(),
                                 "encodeCrustalSurfaceState encodes mid-interval catalog")) {
        return false;
    }
    auto decodedHalfway = planetArchive::decodeCrustalSurfaceState(*encodedHalfway, fields.grid->subdivisionLevel);
    if (!requireArchiveCondition(decodedHalfway.has_value(),
                                 "decodeCrustalSurfaceState decodes mid-interval catalog")) {
        return false;
    }
    static_cast<void>(impacts::evolveCrustalImpacts(surfaceGrid, buildInputs(halfMillionYearsSeconds),
                                                    splitNoArchiveSurface.impactCatalog));
    static_cast<void>(impacts::evolveCrustalImpacts(surfaceGrid, buildInputs(halfMillionYearsSeconds),
                                                    decodedHalfway->impactCatalog));

    const auto& restoredCatalog = decodedHalfway->impactCatalog;
    const auto& referenceCatalog = uninterruptedSurface.impactCatalog;
    float maximumFluenceDifference = 0.0F;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        maximumFluenceDifference = std::max(maximumFluenceDifference,
                                            std::abs(restoredCatalog.cellImpactFluencePerSquareKilometer[cellIndex] -
                                                     referenceCatalog.cellImpactFluencePerSquareKilometer[cellIndex]));
    }
    const bool exactArchiveContinuation = (restoredCatalog == splitNoArchiveSurface.impactCatalog);
    const bool exactDtInvariance =
        restoredCatalog.elapsedBombardmentSeconds == referenceCatalog.elapsedBombardmentSeconds &&
        restoredCatalog.cumulativeBolideCount == referenceCatalog.cumulativeBolideCount &&
        restoredCatalog.cumulativeImpactorAccretedMassKilograms ==
            referenceCatalog.cumulativeImpactorAccretedMassKilograms &&
        restoredCatalog.cumulativeImpactorDeliveredKineticEnergyJoules ==
            referenceCatalog.cumulativeImpactorDeliveredKineticEnergyJoules &&
        restoredCatalog.cumulativeImpactMeltVolumeCubicMeters ==
            referenceCatalog.cumulativeImpactMeltVolumeCubicMeters &&
        restoredCatalog.macroCraters == referenceCatalog.macroCraters &&
        restoredCatalog.cellBakedImpactReliefMeters == referenceCatalog.cellBakedImpactReliefMeters &&
        restoredCatalog.cellSurfaceGenerationId == referenceCatalog.cellSurfaceGenerationId &&
        restoredCatalog.cellMaterialOriginX == referenceCatalog.cellMaterialOriginX &&
        restoredCatalog.cellMaterialOriginY == referenceCatalog.cellMaterialOriginY &&
        restoredCatalog.cellMaterialOriginZ == referenceCatalog.cellMaterialOriginZ &&
        maximumFluenceDifference < 1.0e-6F;
    return requireArchiveCondition(
        fullSummary.stepBolideCount > 0U && exactArchiveContinuation && exactDtInvariance,
        "mid-interval archive save/load continuation at 500 kyr is bitwise identical to unarchived continuation and "
        "matches uninterrupted 1 Myr bolides, mass/energy, macro craters, and baked relief");
}

} // namespace

bool checkPlanetArchiveContinuation() {
    const bool passed = checkTectonicSurfaceLedgerRoundTrip() &&
                        checkCrustalSurfaceMultiSpeciesRoundTripAndRestoration() &&
                        checkMidIntervalBolideArchiveContinuation();
    if (passed) {
        std::puts("4G-3e | archive TectonicsLedger, clean-slate multi-species, pending mobile fluid, and mid-interval "
                  "bolide reload continuation PASS");
    }
    return passed;
}

} // namespace derivean::engine::test
