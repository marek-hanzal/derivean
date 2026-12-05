// Each domain defines its checks in its own translation unit. A failed check reports to stderr and
// exits non-zero, so reaching the end of main means every check passed. Arguments pick the tests
// whose name contains any of them, ignoring case (`simulation-tests plate glaciology`); none runs all.
// `-word` leaves out the tests whose name contains it; `--group name` keeps one group's tests,
// `--groups` lists all groups, and `--fast-groups` lists the default < 30 s unit/paper-benchmark groups.
#include <algorithm>
#include <cctype>
#include <chrono>
#include <cstring>
#include <iostream>
#include <string>
#include <vector>

void testSphereFirst();
void testMantleConvection();
void testPlateMechanics();
void testStructuralContracts();
void testGeologicalMemoryContracts();
void testPlanetaryGridsContracts();
void testEncapsulationAndCausalityContracts();
void testMultiResPreGatesContracts();
void testTransactionalAndMetricContracts();
void testGeologyPipelineContracts();
void testCascadeContracts();
void testCascadeReliefContracts();
void testMeshIndependence();
void testLandscapeReconstructability();
void testPurityAndContracts();
void testMacroHypsometryContracts();
void testSphereCoast();
void testSphereLandform();
void testSphereRiverWater();
void testSphereWind();
void testSphereWeather();
void testGeologicalAgeSeek();
void testCheckpointGolden();
void testSphereHydrology();
void testSphereVolcanic();
void testVolcanicFlow();
void testMaterials();
void testAstronomy();
void testNightSky();
void testWaves();
void testTsunami();
void testImpacts();
void testGlaciology();
void testWorkersClaim();
void testWorkersCeiling();
void testExact();
void testApprox();
void testBasinCompaction();
void testPetrologyBenchmarks();
void testMantleMagmatismBenchmarks();
void testRheologyIsostasyBenchmarks();
void testTectonicsBenchmarks();
void testClimateCarbonBenchmarks();
void testWeatherOceanBenchmarks();
void testSurfaceEventsBenchmarks();
void testMacroGeomorphologyGates();
void testMacroGeomorphologyEpochs();

namespace {

struct Test {
    const char* name;
    void (*run)();
    const char* group;
    bool fast; // true -> runs in default < 30 s unit & paper-benchmark loop
};

constexpr Test Tests[] = {
    // Default fast (< 30 s total) unit, paper-benchmark, and coupled micro-domain contract loop:
    {"testMaterials", testMaterials, "unit", true},
    {"testAstronomy", testAstronomy, "unit", true},
    {"testNightSky", testNightSky, "unit", true},
    {"testExact", testExact, "unit", true},
    {"testApprox", testApprox, "unit", true},
    {"testWorkersClaim", testWorkersClaim, "unit", true},
    {"testWorkersCeiling", testWorkersCeiling, "unit", true},
    {"testGlaciology", testGlaciology, "unit", true},
    {"testBasinCompaction", testBasinCompaction, "unit", true},
    {"testPetrologyBenchmarks", testPetrologyBenchmarks, "papers", true},
    {"testMantleMagmatismBenchmarks", testMantleMagmatismBenchmarks, "papers", true},
    {"testRheologyIsostasyBenchmarks", testRheologyIsostasyBenchmarks, "papers", true},
    {"testTectonicsBenchmarks", testTectonicsBenchmarks, "papers", true},
    {"testClimateCarbonBenchmarks", testClimateCarbonBenchmarks, "papers", true},
    {"testWeatherOceanBenchmarks", testWeatherOceanBenchmarks, "papers", true},
    {"testSurfaceEventsBenchmarks", testSurfaceEventsBenchmarks, "papers", true},
    {"testMantleConvection", testMantleConvection, "contracts", true},
    {"testPlateMechanics", testPlateMechanics, "contracts", true},
    {"testStructuralContracts", testStructuralContracts, "contracts", true},
    {"testGeologicalMemoryContracts", testGeologicalMemoryContracts, "contracts", true},
    {"testPlanetaryGridsContracts", testPlanetaryGridsContracts, "contracts", true},
    {"testEncapsulationAndCausalityContracts", testEncapsulationAndCausalityContracts, "contracts", true},
    {"testMultiResPreGatesContracts", testMultiResPreGatesContracts, "contracts", true},
    {"testTransactionalAndMetricContracts", testTransactionalAndMetricContracts, "contracts", true},
    {"testGeologyPipelineContracts", testGeologyPipelineContracts, "contracts", true},
    {"testCascadeContracts", testCascadeContracts, "contracts", true},
    {"testCascadeReliefContracts", testCascadeReliefContracts, "contracts", true},
    {"testMeshIndependence", testMeshIndependence, "invariance", true},
    {"testLandscapeReconstructability", testLandscapeReconstructability, "invariance", true},
    {"testPurityAndContracts", testPurityAndContracts, "contracts", true},
    {"testMacroHypsometryContracts", testMacroHypsometryContracts, "contracts", true},
    {"testSphereCoast", testSphereCoast, "contracts", true},
    {"testSphereLandform", testSphereLandform, "contracts", true},
    {"testSphereRiverWater", testSphereRiverWater, "contracts", true},
    {"testSphereWind", testSphereWind, "contracts", true},
    {"testTsunami", testTsunami, "contracts", true},
    {"testCheckpointGolden", testCheckpointGolden, "checkpoint", true},

    // Explicit deep-time / emergent multi-Myr & 4.6 Ga suites (`mise -C @simulation run test-deep`):
    {"testSphereFirst", testSphereFirst, "deep-sphere", false},
    {"testGeologicalAgeSeek", testGeologicalAgeSeek, "deep-seek", false},
    {"testSphereHydrology", testSphereHydrology, "deep-surface", false},
    {"testSphereWeather", testSphereWeather, "deep-surface", false},
    {"testWaves", testWaves, "deep-surface", false},
    {"testSphereVolcanic", testSphereVolcanic, "deep-volcanic", false},
    {"testVolcanicFlow", testVolcanicFlow, "deep-volcanic", false},
    {"testImpacts", testImpacts, "deep-volcanic", false},
    {"testMacroGeomorphologyGates", testMacroGeomorphologyGates, "macro", false},
    {"testMacroGeomorphologyEpochs", testMacroGeomorphologyEpochs, "macro-deep", false},
};

std::string lower(std::string text) {
    for (char& c : text) c = char(std::tolower(static_cast<unsigned char>(c)));
    return text;
}

} // namespace

int main(int argc, char** argv) {
    std::cout << std::unitbuf;
    std::cerr << std::unitbuf;
    std::vector<std::string> words, skipped;
    const char* group = nullptr;
    bool fastOnly = false;
    for (int a = 1; a < argc; ++a) {
        if (std::strcmp(argv[a], "--groups") == 0 || std::strcmp(argv[a], "--fast-groups") == 0) {
            const bool onlyFast = std::strcmp(argv[a], "--fast-groups") == 0;
            for (const Test& test : Tests) {
                if (onlyFast && !test.fast) continue;
                if (&test == &Tests[0] || std::none_of(Tests, &test, [&](const Test& before) {
                        return (!onlyFast || before.fast) && std::strcmp(before.group, test.group) == 0;
                    }))
                    std::cout << test.group << '\n';
            }
            return 0;
        }
        if (std::strcmp(argv[a], "--fast") == 0) fastOnly = true;
        else if (std::strcmp(argv[a], "--group") == 0 && a + 1 < argc) group = argv[++a];
        else if (std::strncmp(argv[a], "--", 2) == 0) {
            std::cerr << "unknown option " << argv[a] << '\n';
            return 2;
        } else if (argv[a][0] == '-' && argv[a][1]) skipped.push_back(lower(argv[a] + 1));
        else words.push_back(lower(argv[a]));
    }
    std::vector<const Test*> chosen;
    for (const Test& test : Tests) {
        const std::string name = lower(test.name);
        bool wanted = words.empty();
        for (const std::string& word : words) wanted = wanted || name.find(word) != std::string::npos;
        for (const std::string& word : skipped) wanted = wanted && name.find(word) == std::string::npos;
        if (fastOnly && !test.fast) wanted = false;
        if (group && std::strcmp(group, test.group) != 0) wanted = false;
        if (wanted) chosen.push_back(&test);
    }
    if (group && std::none_of(std::begin(Tests), std::end(Tests), [&](const Test& test) { return std::strcmp(group, test.group) == 0; })) {
        std::cerr << "no test in group " << group << '\n';
        return 2;
    }
    for (const Test* test : chosen) {
        const auto t0 = std::chrono::steady_clock::now();
        std::cout << "RUN  " << test->name << '\n';
        test->run();
        const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::cout << "PASS " << test->name << " (" << sec << " s)\n";
    }
    return 0;
}
