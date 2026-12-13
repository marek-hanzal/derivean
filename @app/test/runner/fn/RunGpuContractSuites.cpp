#include "runner/fn/RunGpuContractSuites.hpp"

#include "GpuContractTests.hpp"
#include "LongitudeSignContractTests.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <iterator>
#include <string_view>

namespace derivean::application::test {
namespace {

struct GpuContractSuite {
    std::string_view selector;
    const char* timingLabel;
    bool (*run)(const GpuContractContext&);
};

template <auto verify> bool runDeviceContract(const GpuContractContext& context) {
    return verify(context.graphicsDevice);
}

constexpr GpuContractSuite suites[]{
    {"hud-upload-retry", "hudUploadRecovery", runDeviceContract<verifyHudUploadRecovery>},
    {"flat-map-longitude", "flatMapLongitude",
     [](const GpuContractContext&) {
         return verifyLongitudeSignFastContracts138();
     }},
    {"surface-hud-layout", "surfaceHudLayout", runDeviceContract<verifySurfaceHudLayout>},
    {"generation-lifecycle", "generationLifecycle", runDeviceContract<verifyGenerationLifecycleHud>},
    {"planet-surface", "planetSurface", runDeviceContract<verifyPlanetSurface>},
    {"thermal-globe-sky", "thermalGlobeSky", runDeviceContract<verifyThermalGlobeSky>},
    {"fault-map", "faultMap", runDeviceContract<verifyFaultMap>},
    {"relief-map", "reliefMap", runDeviceContract<verifyReliefMap>},
    {"plate-map", "plateMap", runDeviceContract<verifyPlateMap>},
    {"magma-inspector", "magmaInspector", runDeviceContract<verifyMagmaInspector>},
    {"magma-map", "magmaMap", runDeviceContract<verifyMagmaMap>},
    {"lava-inspector", "lavaInspector", runDeviceContract<verifyLavaInspector>},
    {"lava-map", "lavaMap", runDeviceContract<verifyLavaMap>},
    {"globe-storage", "globeStorage", runDeviceContract<verifyGlobeStorage>},
    {"eclipse-optics", "eclipseOptics", runDeviceContract<verifyEclipseOptics>},
    {"regional-relief", "regionalRelief",
     [](const GpuContractContext&) {
         return verifyRegionalSurfaceRelief();
     }},
    {"planet-ticks", "planetTicks",
     [](const GpuContractContext&) {
         return verifyPlanetTicks();
     }},
    {"planet-event-map", "planetEventMap", runDeviceContract<verifyPlanetEventMap>},
};

} // namespace

bool runSelectedGpuContract(const char* selector, const GpuContractContext& context) {
    const auto start = std::chrono::steady_clock::now();
    const std::string_view name(selector);
    const auto suite = std::find_if(std::begin(suites), std::end(suites), [&](const GpuContractSuite& entry) {
        return !name.empty() && name == entry.selector;
    });
    bool passed = false;
    if (suite == std::end(suites)) {
        std::fprintf(stderr, "[test-gpu] unknown --only suite: %s\n", selector);
    } else {
        passed = suite->run(context);
    }
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    std::printf("[test-gpu] suite=%s result=%s elapsed=%.2fs\n", selector, passed ? "PASS" : "FAIL", seconds);
    return passed;
}

GpuContractResults runFullGpuContracts(const GpuContractContext& context) {
    GpuContractResults results;
    for (const auto& suite : suites) {
        const auto start = std::chrono::steady_clock::now();
        const bool passed = suite.run(context);
        const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        std::printf("[test-gpu] timing %-22s = %5.2fs (%s)\n", suite.timingLabel, seconds, passed ? "PASS" : "FAIL");
        results.passed &= passed;
        results.summaryResults.emplace_back(suite.timingLabel, passed);
    }
    return results;
}

void printGpuContractSummary(const GpuContractResults& results) {
    for (const auto& [label, passed] : results.summaryResults) {
        std::printf(" | %s=%s", label, passed ? "PASS" : "FAIL");
    }
}

} // namespace derivean::application::test
