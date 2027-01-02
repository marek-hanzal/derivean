// Cohesive StringIdentifier verification suite (299 lines): checks compile-time RFC 9923 FNV-1a vectors,
// runtime/compile-time parity, debug reverse-lookup registry lifecycle & concurrency, and engine hot-path tables.
#include "string-identifier/StringIdentifierTests.hpp"

#include "live-surface-time/constant/DayNightTimeScaleConstants.hpp"
#include "live-surface-time/fn/DayNightTimeScaleOperations.hpp"
#include "planet-persistence/constant/PlanetArchiveConstants.hpp"
#include "planet-poi/schema/PointOfInterestCategory.hpp"
#include "string-identifier/constant/StringIdentifierConstants.hpp"
#include "string-identifier/fn/DebugStringIdentifierRegistry.hpp"
#include "string-identifier/fn/StringIdentifierOperations.hpp"
#include "string-identifier/schema/CompileTimeStringIdentifier.hpp"
#include "string-identifier/schema/StringIdentifier.hpp"
#include "string-identifier/schema/StringIdentifierHash.hpp"
#include "string-identifier/service/StringIdentifierDebugRegistry.hpp"
#include "surface-inspection/constant/SurfaceMatterClassLabels.hpp"
#include "surface-inspection/fn/LookupSurfaceMatterClass.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"

#include <array>
#include <atomic>
#include <cstdint>
#include <cstdio>
#include <format>
#include <latch>
#include <string>
#include <string_view>
#include <thread>
#include <type_traits>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::stringIdentifier;
using namespace derivean::engine::stringIdentifier::literals;

// Compile-time RFC 9923 64-bit FNV-1a reference vector verification.
static_assert(makeCompileTimeStringIdentifier("").isEmpty());
static_assert(makeCompileTimeStringIdentifier("").value == emptyStringIdentifierValue);
static_assert(makeCompileTimeStringIdentifier("a").value == 0xAF63DC4C8601EC8CULL);
static_assert(makeCompileTimeStringIdentifier("foobar").value == 0x85944171F73967E8ULL);
static_assert(makeCompileTimeStringIdentifier("chongo <Landon Curt Noll> /\\../\\").value == 0x2C8F4C9AF81BCF06ULL);
static_assert("foobar"_stringIdentifier == makeCompileTimeStringIdentifier("foobar"));
static_assert(CompileTimeStringIdentifier{"foobar"}.identifier == makeCompileTimeStringIdentifier("foobar"));
static_assert(sizeof(StringIdentifier) == sizeof(std::uint64_t));
static_assert(std::is_trivially_copyable_v<StringIdentifier>);
static_assert(combineStringIdentifiers("a"_stringIdentifier, "bc"_stringIdentifier) !=
              combineStringIdentifiers("ab"_stringIdentifier, "c"_stringIdentifier));
static_assert(combineStringIdentifiers("alpha"_stringIdentifier, "beta"_stringIdentifier) !=
              combineStringIdentifiers("beta"_stringIdentifier, "alpha"_stringIdentifier));
static_assert(combineStringIdentifierWithInteger("pipeline"_stringIdentifier, 0U) != "pipeline"_stringIdentifier);
static_assert(combineStringIdentifierWithInteger("pipeline"_stringIdentifier, 1U) !=
              combineStringIdentifierWithInteger("pipeline"_stringIdentifier, 2U));

[[nodiscard]] bool verifyCompileTimeAndRuntimeParity() {
    constexpr std::array<std::string_view, 7U> sampleKeys{{
        "",
        "a",
        "foobar",
        "shader/visibility-buffer/DeferredSurfaceShadingFull.frag",
        "igneous-granite",
        "orogenic-fold-belt",
        "quicksave",
    }};
    constexpr std::array<StringIdentifier, 7U> compileTimeIdentifiers{{
        makeCompileTimeStringIdentifier(""),
        makeCompileTimeStringIdentifier("a"),
        makeCompileTimeStringIdentifier("foobar"),
        makeCompileTimeStringIdentifier("shader/visibility-buffer/DeferredSurfaceShadingFull.frag"),
        makeCompileTimeStringIdentifier("igneous-granite"),
        makeCompileTimeStringIdentifier("orogenic-fold-belt"),
        makeCompileTimeStringIdentifier("quicksave"),
    }};

    for (std::size_t index = 0U; index < sampleKeys.size(); ++index) {
        const std::string runtimeCopy(sampleKeys[index]);
        const StringIdentifier runtimeIdentifier = hashStringIdentifier(runtimeCopy);
        if (runtimeIdentifier != compileTimeIdentifiers[index]) {
            std::fprintf(stderr, "[FAIL] StringIdentifier: compile-time/runtime mismatch at index %zu\n", index);
            return false;
        }
    }

    // Verify std::unordered_map keyed directly by StringIdentifier (with StringIdentifierHash and std::hash).
    std::unordered_map<StringIdentifier, std::uint32_t, StringIdentifierHash> identifierMap;
    std::unordered_map<StringIdentifier, std::uint32_t> standardHashMap;
    for (std::size_t index = 1U; index < sampleKeys.size(); ++index) {
        identifierMap.emplace(compileTimeIdentifiers[index], static_cast<std::uint32_t>(index));
        standardHashMap.emplace(compileTimeIdentifiers[index], static_cast<std::uint32_t>(index));
    }
    for (std::size_t index = 1U; index < sampleKeys.size(); ++index) {
        const auto foundExplicit = identifierMap.find(compileTimeIdentifiers[index]);
        const auto foundStandard = standardHashMap.find(compileTimeIdentifiers[index]);
        if (foundExplicit == identifierMap.end() || foundExplicit->second != static_cast<std::uint32_t>(index) ||
            foundStandard == standardHashMap.end() || foundStandard->second != static_cast<std::uint32_t>(index)) {
            std::fprintf(stderr, "[FAIL] StringIdentifier: unordered_map lookup failed at index %zu\n", index);
            return false;
        }
    }

    if (planetPersistence::defaultPlanetStorageSlotIdentifier !=
        hashStringIdentifier(planetPersistence::defaultPlanetStorageSlotName)) {
        std::fprintf(stderr, "[FAIL] StringIdentifier: defaultPlanetStorageSlotIdentifier mismatch\n");
        return false;
    }

    return true;
}

[[nodiscard]] bool verifyDebugRegistryLifecycleAndConcurrency() {
    StringIdentifierDebugRegistry localRegistry;
    if (localRegistry.registeredCount() != 0U ||
        localRegistry.registerSymbol("") != StringIdentifierRegistrationOutcome::EmptyIgnored ||
        localRegistry.registerExplicitSymbol(StringIdentifier{}, "ignored") !=
            StringIdentifierRegistrationOutcome::EmptyIgnored ||
        localRegistry.resolveSymbol(StringIdentifier{}).has_value()) {
        std::fprintf(stderr, "[FAIL] StringIdentifier: empty debug registry guard failed\n");
        return false;
    }

    StringIdentifier graniteIdentifier{};
    if (localRegistry.registerSymbol("igneous-granite", &graniteIdentifier) !=
            StringIdentifierRegistrationOutcome::Inserted ||
        graniteIdentifier != makeCompileTimeStringIdentifier("igneous-granite")) {
        std::fprintf(stderr, "[FAIL] StringIdentifier: initial symbol insertion failed\n");
        return false;
    }

    if (localRegistry.registerSymbol("igneous-granite") != StringIdentifierRegistrationOutcome::AlreadyRegistered) {
        std::fprintf(stderr, "[FAIL] StringIdentifier: idempotent re-registration failed\n");
        return false;
    }

    if (localRegistry.registerExplicitSymbol(graniteIdentifier, "conflicting-symbol") !=
        StringIdentifierRegistrationOutcome::CollisionDetected) {
        std::fprintf(stderr, "[FAIL] StringIdentifier: collision detection failed\n");
        return false;
    }

    const auto resolvedGranite = localRegistry.resolveSymbol(graniteIdentifier);
    if (!resolvedGranite.has_value() || *resolvedGranite != "igneous-granite") {
        std::fprintf(stderr, "[FAIL] StringIdentifier: reverse lookup mismatch\n");
        return false;
    }

    // Concurrent multi-threaded registration and reverse lookup stress test.
    constexpr std::size_t workerCount = 4U;
    constexpr std::size_t symbolsPerWorker = 128U;
    std::latch startGate(static_cast<std::ptrdiff_t>(workerCount));
    std::atomic_bool workersSucceeded{true};
    std::vector<std::thread> workers;
    workers.reserve(workerCount);
    for (std::size_t workerIndex = 0U; workerIndex < workerCount; ++workerIndex) {
        workers.emplace_back([&, workerIndex]() {
            startGate.arrive_and_wait();
            for (std::size_t symbolIndex = 0U; symbolIndex < symbolsPerWorker; ++symbolIndex) {
                const std::string label = std::format("worker-{}-symbol-{}", workerIndex, symbolIndex);
                StringIdentifier identifier{};
                const auto outcome = localRegistry.registerSymbol(label, &identifier);
                const auto resolved = localRegistry.resolveSymbol(identifier);
                if (outcome != StringIdentifierRegistrationOutcome::Inserted || !resolved.has_value() ||
                    *resolved != label) {
                    workersSucceeded.store(false, std::memory_order_relaxed);
                    return;
                }
            }
        });
    }
    for (std::thread& worker : workers) {
        worker.join();
    }
    if (!workersSucceeded.load(std::memory_order_relaxed) ||
        localRegistry.registeredCount() != 1U + workerCount * symbolsPerWorker) {
        std::fprintf(stderr, "[FAIL] StringIdentifier: concurrent debug registry check failed\n");
        return false;
    }

    localRegistry.clear();
    if (localRegistry.registeredCount() != 0U || localRegistry.resolveSymbol(graniteIdentifier).has_value()) {
        std::fprintf(stderr, "[FAIL] StringIdentifier: debug registry clear failed\n");
        return false;
    }

    // Verify compile-time build gating behavior of the global debug/inspector registry.
    const std::string hexadecimal = formatStringIdentifierHexadecimal(makeCompileTimeStringIdentifier("a"));
    if (hexadecimal != "0xAF63DC4C8601EC8C") {
        std::fprintf(stderr, "[FAIL] StringIdentifier: hexadecimal format mismatch (%s)\n", hexadecimal.c_str());
        return false;
    }

    constexpr CompileTimeStringIdentifier testGlobalSymbol{"string-identifier-global-gate-check"};
    const StringIdentifier registeredGlobal = registerDebugStringIdentifier(testGlobalSymbol);
    if (registeredGlobal != testGlobalSymbol.identifier) {
        std::fprintf(stderr, "[FAIL] StringIdentifier: global registration returned wrong identifier\n");
        return false;
    }
    if constexpr (isDebugStringIdentifierRegistryEnabled()) {
        const auto resolvedGlobal = resolveDebugStringIdentifier(registeredGlobal);
        if (!resolvedGlobal.has_value() || *resolvedGlobal != "string-identifier-global-gate-check") {
            std::fprintf(stderr, "[FAIL] StringIdentifier: enabled global debug registry lookup failed\n");
            return false;
        }
        clearDebugStringIdentifierRegistry();
    } else {
        if (resolveDebugStringIdentifier(registeredGlobal).has_value() ||
            debugStringIdentifierRegistryEntryCount() != 0U ||
            formatDebugStringIdentifier(registeredGlobal) != formatStringIdentifierHexadecimal(registeredGlobal)) {
            std::fprintf(stderr, "[FAIL] StringIdentifier: release build global debug registry must be compiled out\n");
            return false;
        }
    }

    return true;
}

[[nodiscard]] bool verifyEngineHotPathTables() {
    // 1. All 28 surface matter classes round-trip through 64-bit StringIdentifier and key lookups.
    std::unordered_set<StringIdentifier, StringIdentifierHash> seenMaterialIdentifiers;
    for (std::uint8_t rowIndex = 0U; rowIndex < surfaceExplorer::surfaceMatterClassCount; ++rowIndex) {
        const auto& descriptor = surfaceInspection::lookupSurfaceMatterClassDescriptor(rowIndex);
        if (!seenMaterialIdentifiers.insert(descriptor.stableKeyIdentifier).second) {
            std::fprintf(stderr, "[FAIL] StringIdentifier: duplicate surface matter StringIdentifier at row %u\n",
                         static_cast<unsigned>(rowIndex));
            return false;
        }
        const auto byIdentifier =
            surfaceInspection::findSurfaceMatterClassByStringIdentifier(descriptor.stableKeyIdentifier);
        const auto byKey = surfaceInspection::findSurfaceMatterClassByKey(descriptor.stableKey);
        if (!byIdentifier.has_value() || *byIdentifier != rowIndex || !byKey.has_value() || *byKey != rowIndex) {
            std::fprintf(stderr, "[FAIL] StringIdentifier: surface matter lookup round-trip failed at row %u\n",
                         static_cast<unsigned>(rowIndex));
            return false;
        }
    }
    if (surfaceInspection::findSurfaceMatterClassByStringIdentifier(StringIdentifier{}).has_value() ||
        surfaceInspection::findSurfaceMatterClassByKey("non-existent-matter").has_value()) {
        std::fprintf(stderr, "[FAIL] StringIdentifier: unknown surface matter was unexpectedly matched\n");
        return false;
    }

    // 2. All 10 terrain archetypes round-trip through StringIdentifier and key lookups.
    for (const auto archetype : terrainArchetypes::orderedArchetypeIdentifiers) {
        const StringIdentifier identifier = terrainArchetypes::archetypeIdentifierStringIdentifier(archetype);
        const std::string_view key = terrainArchetypes::archetypeIdentifierStableKey(archetype);
        if (terrainArchetypes::archetypeIdentifierFromStringIdentifier(identifier) != archetype ||
            terrainArchetypes::archetypeIdentifierFromKey(key) != archetype) {
            std::fprintf(stderr, "[FAIL] StringIdentifier: archetype lookup round-trip failed\n");
            return false;
        }
    }
    if (terrainArchetypes::archetypeIdentifierFromStringIdentifier(StringIdentifier{}).has_value() ||
        terrainArchetypes::archetypeIdentifierFromKey("unknown-archetype").has_value()) {
        std::fprintf(stderr, "[FAIL] StringIdentifier: unknown archetype was unexpectedly matched\n");
        return false;
    }

    // 3. All 5 POI categories round-trip through StringIdentifier and key lookups.
    for (const auto category : planetPointOfInterest::orderedPointOfInterestCategories) {
        const StringIdentifier identifier = planetPointOfInterest::pointOfInterestCategoryStringIdentifier(category);
        const std::string_view key = planetPointOfInterest::pointOfInterestCategoryKey(category);
        if (planetPointOfInterest::pointOfInterestCategoryFromStringIdentifier(identifier) != category ||
            planetPointOfInterest::pointOfInterestCategoryFromKey(key) != category) {
            std::fprintf(stderr, "[FAIL] StringIdentifier: POI category lookup round-trip failed\n");
            return false;
        }
    }

    // 4. All 5 Day-Night time scale presets + "0x" alias round-trip cleanly.
    for (const auto& descriptor : liveSurfaceTime::dayNightTimeScaleDescriptors) {
        if (liveSurfaceTime::dayNightTimeScaleStringIdentifier(descriptor.preset) != descriptor.stableKeyIdentifier ||
            liveSurfaceTime::findDayNightTimeScalePresetByStringIdentifier(descriptor.stableKeyIdentifier) !=
                descriptor.preset ||
            liveSurfaceTime::parseDayNightTimeScalePreset(descriptor.identifier) != descriptor.preset) {
            std::fprintf(stderr, "[FAIL] StringIdentifier: Day-Night time scale lookup round-trip failed\n");
            return false;
        }
    }
    if (liveSurfaceTime::findDayNightTimeScalePresetByStringIdentifier("0x"_stringIdentifier) !=
            liveSurfaceTime::DayNightTimeScalePreset::Paused ||
        liveSurfaceTime::parseDayNightTimeScalePreset("0x") != liveSurfaceTime::DayNightTimeScalePreset::Paused ||
        liveSurfaceTime::parseDayNightTimeScalePreset("999x").has_value()) {
        std::fprintf(stderr, "[FAIL] StringIdentifier: Day-Night time scale alias/rejection failed\n");
        return false;
    }

    return true;
}

} // namespace

bool checkStringIdentifiers() {
    return verifyCompileTimeAndRuntimeParity() && verifyDebugRegistryLifecycleAndConcurrency() &&
           verifyEngineHotPathTables();
}

} // namespace derivean::engine::test
