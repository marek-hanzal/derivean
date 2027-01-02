#include "sandbox-planet/SandboxPlanetTests.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-run/fn/CheckConfiguration.hpp"
#include "planet-run/schema/Configuration.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include "sandbox-planet/constant/SandboxPlanetLayout.hpp"
#include "sandbox-planet/fn/BuildSandboxPlanetColumns.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "surface-relief/fn/LocateSurfaceReliefTriangle.hpp"
#include "terrain-archetypes/fn/BuildPlanetArchetypeCatalog.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/ResolveArchetypeGeologicalStackRecipe.hpp"
#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <array>
#include <chrono>
#include <cstdio>
#include <limits>
#include <numbers>
#include <thread>
#include <utility>

namespace derivean::engine::test {
namespace {

[[nodiscard]] planetRun::Status waitUntilSandboxSettled(planetRun::PlanetRun& run) {
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(10);
    while (std::chrono::steady_clock::now() < deadline) {
        auto status = run.read();
        if (status.phase == planetRun::Phase::paused || status.phase == planetRun::Phase::failed) {
            return status;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
    return run.read();
}

} // namespace

bool checkSandboxPlanet() {
    using namespace sandboxPlanet;
    using namespace terrainArchetypes;

    core::WorkQueue fourThreadQueue{4U};
    planetRun::Configuration configuration{};
    configuration.seed = defaultSandboxPlanetSeed;
    configuration.surfaceRefinements = defaultSandboxSurfaceRefinements;
    configuration.stepCount = defaultSandboxStepCount;
    configuration.targetStep = defaultSandboxStepCount;
    configuration.potentialTemperatureKelvin = defaultSandboxMantlePotentialTemperatureKelvin;
    configuration.initializationMode = planetRun::PlanetInitializationMode::SandboxShowcase;
    const auto parameters = planetRun::toPlanetParameters(configuration);

    // 1. Measure build time at default L6 resolution and verify full physical validation.
    const auto startTime = std::chrono::steady_clock::now();
    auto builtFourThread = buildSandboxPlanetColumns(parameters, &fourThreadQueue);
    const double buildMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startTime).count();
    if (!builtFourThread) {
        std::fprintf(stderr, "[FAIL] SandboxPlanetTests: buildSandboxPlanetColumns failed: %s\n",
                     builtFourThread.error().c_str());
        return false;
    }
    const auto& columns = *builtFourThread;
    if (auto valid = simulation::planetColumns::validatePlanetColumnsState(columns, &fourThreadQueue); !valid) {
        std::fprintf(stderr, "[FAIL] SandboxPlanetTests: validatePlanetColumnsState failed: %s\n",
                     valid.error().c_str());
        return false;
    }

    // 2. Verify catalog detects all 8 final-world non-fallback archetypes with >= 1 pin each, 0 MoltenSilicateOcean,
    //    and 0.0% Fallback.
    const PlanetArchetypeCatalog catalog = buildPlanetArchetypeCatalog(columns, {}, {}, &fourThreadQueue);
    std::printf("  [sandbox-planet] L%u (%u cols) build=%.1f ms | fallback=%u (%.3f%%) | totalPins=%zu\n",
                configuration.surfaceRefinements, columns.columnCount(), buildMilliseconds, catalog.fallbackColumnCount,
                catalog.fallbackCoverageFraction * 100.0, catalog.pins.size());
    for (const ArchetypeIdentifier identifier : orderedArchetypeIdentifiers) {
        const auto& summary = catalog.summaries[archetypeIdentifierIndex(identifier)];
        std::printf("    %-26s cols=%5u (%5.2f%%) pins=%u\n",
                    std::string(archetypeIdentifierStableKey(identifier)).c_str(), summary.columnCount,
                    summary.coverageFraction * 100.0, summary.pinCount);
        if (identifier == ArchetypeIdentifier::Fallback || identifier == ArchetypeIdentifier::MoltenSilicateOcean) {
            if (summary.columnCount != 0U || summary.pinCount != 0U) {
                std::fprintf(stderr, "[FAIL] SandboxPlanetTests: expected 0 %s columns/pins, got cols=%u pins=%u\n",
                             std::string(archetypeIdentifierStableKey(identifier)).c_str(), summary.columnCount,
                             summary.pinCount);
                return false;
            }
            continue;
        }
        if (summary.columnCount == 0U || summary.pinCount == 0U) {
            std::fprintf(stderr, "[FAIL] SandboxPlanetTests: archetype %s missing (cols=%u pins=%u)\n",
                         std::string(archetypeIdentifierStableKey(identifier)).c_str(), summary.columnCount,
                         summary.pinCount);
            return false;
        }
    }

    // 3. Bitwise determinism across repeated builds (1T == 4T) and warm 4T latency check.
    const auto warmStartTime = std::chrono::steady_clock::now();
    auto builtWarmFourThread = buildSandboxPlanetColumns(parameters, &fourThreadQueue);
    const double warmMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - warmStartTime).count();
    auto builtSingleThread = buildSandboxPlanetColumns(parameters, nullptr);
    if (!builtWarmFourThread || !builtSingleThread) {
        std::fprintf(stderr, "[FAIL] SandboxPlanetTests: repeat sandbox build failed\n");
        return false;
    }
    std::printf("  [sandbox-planet] warm L%u 4T build=%.1f ms\n", configuration.surfaceRefinements, warmMilliseconds);
    const bool bitwiseMatch = columns.elevationMeters == builtSingleThread->elevationMeters &&
                              columns.surfaceTemperatureKelvin == builtSingleThread->surfaceTemperatureKelvin &&
                              columns.waterMassKilograms == builtSingleThread->waterMassKilograms &&
                              columns.crustInternalEnergyJoules == builtSingleThread->crustInternalEnergyJoules &&
                              columns.mantleInternalEnergyJoules == builtSingleThread->mantleInternalEnergyJoules &&
                              columns.atmosphere == builtSingleThread->atmosphere &&
                              catalog == buildPlanetArchetypeCatalog(*builtSingleThread, {}, {}, nullptr);
    if (!bitwiseMatch) {
        std::fprintf(stderr, "[FAIL] SandboxPlanetTests: 1T vs 4T sandbox determinism mismatch\n");
        return false;
    }

    // 4. Verify PlanetRun initializes paused at 4.568 Gyr, builds full 3D process relief, and classifies every
    //    standalone showcase island cleanly in 3D (with live Budyko aridity & hydrologic drainage!).
    planetRun::PlanetRun run;
    if (!run.start(configuration)) {
        std::fprintf(stderr, "[FAIL] SandboxPlanetTests: PlanetRun::start(SandboxShowcase) failed\n");
        return false;
    }
    const auto status = waitUntilSandboxSettled(run);
    if (status.phase != planetRun::Phase::paused || !status.snapshot || !status.snapshot->sample ||
        status.snapshot->sample->time.step != defaultSandboxStepCount ||
        status.snapshot->sample->time.stepCount != defaultSandboxStepCount || status.snapshot->revision() != 1U) {
        std::fprintf(stderr, "[FAIL] SandboxPlanetTests: unexpected Sandbox PlanetRun initial state (error=%s)\n",
                     status.error.c_str());
        return false;
    }

    const auto reliefData =
        surfaceExplorer::buildAuthoritativeCrustalReliefData(*status.snapshot, &fourThreadQueue, true, true);
    for (const SandboxIslandDescriptor& descriptor : sandboxIslandDescriptors) {
        if (descriptor.useTransitionStrip) {
            continue;
        }
        const double latitudeDegrees = descriptor.centerLatitudeRadians * (180.0 / std::numbers::pi);
        const double longitudeDegrees = descriptor.centerLongitudeRadians * (180.0 / std::numbers::pi);
        const auto direction =
            simulation::sphere::computeDirectionFromGeographicDegrees(latitudeDegrees, longitudeDegrees);
        std::uint32_t triangleHint = std::numeric_limits<std::uint32_t>::max();
        const WorldArchetypeContext directContext = sampleWorldArchetypeContextFromPlanetaryReliefDirect(
            reliefData.relief, direction, reliefData.relief.referenceRadiusMeters, triangleHint, nullptr, nullptr,
            nullptr, {});
        const RegionalArchetypeWeights directWeights = evaluateRegionalArchetype(directContext);
        std::printf("    [3D relief] (%5.1f, %6.1f) -> %-26s aridity=%.2f runoff=%.1f m3/s elev=%.0f m T=%.1f K\n",
                    latitudeDegrees, longitudeDegrees,
                    std::string(archetypeIdentifierStableKey(directWeights.primaryIdentifier)).c_str(),
                    directContext.budykoAridityIndex, directContext.runoffDischargeCubicMetersPerSecond,
                    directContext.elevationMeters, directContext.surfaceTemperatureKelvin);
        if (directWeights.primaryIdentifier != descriptor.targetArchetype || directWeights.isFallback) {
            std::fprintf(stderr,
                         "[FAIL] SandboxPlanetTests: 3D relief island at (%.1f, %.1f) classified as %s instead of %s "
                         "(aridity=%.2f runoff=%.2f elev=%.1f T=%.1f)\n",
                         latitudeDegrees, longitudeDegrees,
                         std::string(archetypeIdentifierStableKey(directWeights.primaryIdentifier)).c_str(),
                         std::string(archetypeIdentifierStableKey(descriptor.targetArchetype)).c_str(),
                         directContext.budykoAridityIndex, directContext.runoffDischargeCubicMetersPerSecond,
                         directContext.elevationMeters, directContext.surfaceTemperatureKelvin);
            return false;
        }
    }

    // Verify the dedicated prismatic cooling outcrop island (#11) receives an [A] archetype pin and activates
    // data-driven prismatic cooling joints and faceted polyhedral cliff blocks (embedded megablock clutter disabled
    // #815).
    const double prismaticLatitudeDegrees =
        prismaticCoolingOutcropShowcaseIsland.centerLatitudeRadians * (180.0 / std::numbers::pi);
    const double prismaticLongitudeDegrees =
        prismaticCoolingOutcropShowcaseIsland.centerLongitudeRadians * (180.0 / std::numbers::pi);
    const auto prismaticDirection =
        simulation::sphere::computeDirectionFromGeographicDegrees(prismaticLatitudeDegrees, prismaticLongitudeDegrees);
    std::uint32_t prismaticTriangleHint = std::numeric_limits<std::uint32_t>::max();
    const WorldArchetypeContext prismaticContext = sampleWorldArchetypeContextFromPlanetaryReliefDirect(
        reliefData.relief, prismaticDirection, reliefData.relief.referenceRadiusMeters, prismaticTriangleHint, nullptr,
        nullptr, nullptr, {});
    const RegionalArchetypeWeights prismaticWeights = evaluateRegionalArchetype(prismaticContext);
    const ResolvedGeologicalStackRecipe prismaticRecipe =
        resolveArchetypeGeologicalStackRecipe(prismaticWeights.primaryIdentifier, prismaticContext, prismaticWeights);
    bool foundPrismaticPin = false;
    for (const PlanetArchetypePin& pin : catalog.pins) {
        const double angularSeparationCosine = core::computeDotProduct(pin.unitDirection, prismaticDirection);
        if (pin.identifier == prismaticCoolingOutcropShowcaseIsland.targetArchetype &&
            angularSeparationCosine >= std::cos(7.5 * std::numbers::pi / 180.0)) {
            foundPrismaticPin = true;
            break;
        }
    }
    if (!foundPrismaticPin || !prismaticRecipe.active || prismaticRecipe.recipe.columnarCoolingJointWeight < 0.85 ||
        prismaticRecipe.recipe.facetedPolyhedralBlockWeight < 0.70 ||
        prismaticRecipe.recipe.embeddedMegablockWeight != 0.0) {
        std::fprintf(stderr,
                     "[FAIL] SandboxPlanetTests: prismatic outcrop pin/recipe invariant failed (pin=%d active=%d "
                     "columnar=%.2f faceted=%.2f megablock=%.2f)\n",
                     foundPrismaticPin ? 1 : 0, prismaticRecipe.active ? 1 : 0,
                     prismaticRecipe.recipe.columnarCoolingJointWeight,
                     prismaticRecipe.recipe.facetedPolyhedralBlockWeight,
                     prismaticRecipe.recipe.embeddedMegablockWeight);
        return false;
    }

    // Verify all 5 zones along the equatorial Transition Island classify cleanly in 3D relief.
    constexpr std::array<std::pair<double, ArchetypeIdentifier>, 5U> transitionZoneProbes{{
        {-8.0, ArchetypeIdentifier::GlacialCryosphereTrough},
        {-4.0, ArchetypeIdentifier::OrogenicFoldBelt},
        {0.0, ArchetypeIdentifier::StratifiedFluvialIncision},
        {4.0, ArchetypeIdentifier::CarbonateCascadeTerrace},
        {8.0, ArchetypeIdentifier::HumusCanopyFloor},
    }};
    for (const auto& [longitudeDegrees, expectedArchetype] : transitionZoneProbes) {
        const auto direction = simulation::sphere::computeDirectionFromGeographicDegrees(0.0, longitudeDegrees);
        std::uint32_t triangleHint = std::numeric_limits<std::uint32_t>::max();
        const WorldArchetypeContext directContext = sampleWorldArchetypeContextFromPlanetaryReliefDirect(
            reliefData.relief, direction, reliefData.relief.referenceRadiusMeters, triangleHint, nullptr, nullptr,
            nullptr, {});
        const RegionalArchetypeWeights directWeights = evaluateRegionalArchetype(directContext);
        if (directWeights.primaryIdentifier != expectedArchetype || directWeights.isFallback) {
            std::fprintf(
                stderr, "[FAIL] SandboxPlanetTests: Transition Island at (0.0, %.1f) classified as %s instead of %s\n",
                longitudeDegrees, std::string(archetypeIdentifierStableKey(directWeights.primaryIdentifier)).c_str(),
                std::string(archetypeIdentifierStableKey(expectedArchetype)).c_str());
            return false;
        }
    }

    // 5. Verify DayTime entry works cleanly from the mature paused Sandbox state.
    if (!run.enterDayTime()) {
        std::fprintf(stderr, "[FAIL] SandboxPlanetTests: enterDayTime failed on Sandbox planet\n");
        return false;
    }
    const auto dayTimeStatus = waitUntilSandboxSettled(run);
    if (dayTimeStatus.phase != planetRun::Phase::paused || !dayTimeStatus.snapshot ||
        dayTimeStatus.snapshot->sample->time.mode != simulation::time::TimeMode::DayTime) {
        std::fprintf(stderr, "[FAIL] SandboxPlanetTests: Sandbox DayTime transition failed\n");
        return false;
    }
    return true;
}

} // namespace derivean::engine::test
