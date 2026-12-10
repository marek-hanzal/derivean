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
    const char* fullTimingLabel;
    bool (*run)(const GpuContractContext&);
    bool includeInFastLoop = false;
    bool reportInSummary = false;
};

template <auto verify>
bool runDeviceContract(const GpuContractContext& context) {
    return verify(context.graphicsDevice);
}

constexpr GpuContractSuite suites[]{
    {"hud-upload-retry", "hudUploadRecovery", runDeviceContract<verifyHudUploadRecovery>, true, true},
    {"flat-map-longitude", "flatMapLongitude", [](const GpuContractContext&) { return verifyLongitudeSignFastContracts138(); }, true, true},
    {"surface-hud-layout", "surfaceHudLayout", runDeviceContract<verifySurfaceHudLayout>, true, true},
    {"planet-surface", "planetSurface", runDeviceContract<verifyPlanetSurface>, true, true},
    {"thermal-globe-sky", "thermalGlobeSky", runDeviceContract<verifyThermalGlobeSky>, true, true},
    {"eclipse-optics", "eclipseOptics", runDeviceContract<verifyEclipseOptics>, true, true},
    {"regional-relief", "regionalRelief", [](const GpuContractContext&) { return verifyRegionalSurfaceRelief(); }, false, true},
    {"surface-cooling-session", "surfaceCoolingSession", [](const GpuContractContext&) { return verifySurfaceCoolingSession(); }, false, true},
    {"planet-event-map", "planetEventMap", runDeviceContract<verifyPlanetEventMap>, false, true},
};

bool runFastGpuContracts(const GpuContractContext& context) {
    bool passed = true;
    for (const auto& suite : suites) {
        if (!suite.includeInFastLoop) continue;
        const auto start = std::chrono::steady_clock::now();
        const bool suitePassed = suite.run(context);
        const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        std::printf("[test-gpu] fast   %-22s = %5.2fs (%s)\n", suite.fullTimingLabel, seconds, suitePassed ? "PASS" : "FAIL");
        passed &= suitePassed;
    }
    return passed;
}

} // namespace

bool runSelectedGpuContract(const char* selector, const GpuContractContext& context) {
    const auto start = std::chrono::steady_clock::now();
    const std::string_view name(selector);
    bool passed = false;
    if (name == "fast") {
        passed = runFastGpuContracts(context);
    } else {
        const auto suite = std::find_if(std::begin(suites), std::end(suites), [&](const GpuContractSuite& entry) {
            return !name.empty() && name == entry.selector;
        });
        if (suite == std::end(suites)) {
            std::fprintf(stderr, "[test-gpu] unknown --only suite: %s\n", selector);
        } else {
            passed = suite->run(context);
        }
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
        std::printf("[test-gpu] timing %-22s = %5.2fs (%s)\n", suite.fullTimingLabel, seconds, passed ? "PASS" : "FAIL");
        results.passed &= passed;
        if (suite.reportInSummary) {
            results.summaryResults.emplace_back(suite.fullTimingLabel, passed);
        }
    }
    return results;
}

void printGpuContractSummary(const GpuContractResults& results) {
    for (const auto& [label, passed] : results.summaryResults) {
        std::printf(" | %s=%s", label, passed ? "PASS" : "FAIL");
    }
}

} // namespace derivean::application::test
