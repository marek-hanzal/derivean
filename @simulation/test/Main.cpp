// Each domain defines its checks in its own translation unit. A failed check reports to stderr and
// exits non-zero, so reaching the end of main means every check passed. Arguments pick the tests
// whose name contains any of them, ignoring case (`simulation-tests sphere waves`); none runs all.
// `-word` leaves out the tests whose name contains it; `--group name` keeps one group's tests,
// and `--groups` lists the groups.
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
void testSphereCoast();
void testSphereLandform();
void testGeologicalAgeSeek();
void testSphereHydrology();
void testSphereRiverWater();
void testSphereWind();
void testSphereWeather();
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
void testMacroGeomorphologyGates();
void testMacroGeomorphologyEpochs();

namespace {

struct Test {
    const char* name;
    void (*run)();
    const char* group;
};

constexpr Test Tests[] = {
    {"testSphereFirst", testSphereFirst, "sphere"},
    {"testMantleConvection", testMantleConvection, "sphere"},
    {"testPlateMechanics", testPlateMechanics, "sphere"},
    {"testStructuralContracts", testStructuralContracts, "sphere"},
    {"testSphereCoast", testSphereCoast, "sphere"},
    {"testSphereLandform", testSphereLandform, "sphere"},
    {"testGeologicalAgeSeek", testGeologicalAgeSeek, "sphere"},
    {"testSphereHydrology", testSphereHydrology, "sphere"},
    {"testSphereRiverWater", testSphereRiverWater, "sphere"},
    {"testSphereWind", testSphereWind, "sphere"},
    {"testSphereWeather", testSphereWeather, "sphere"},
    {"testSphereVolcanic", testSphereVolcanic, "sphere"},
    {"testVolcanicFlow", testVolcanicFlow, "sphere"},
    {"testMaterials", testMaterials, "unit"},
    {"testAstronomy", testAstronomy, "unit"},
    {"testNightSky", testNightSky, "unit"},
    {"testWaves", testWaves, "sphere"},
    {"testTsunami", testTsunami, "sphere"},
    {"testImpacts", testImpacts, "sphere"},
    {"testGlaciology", testGlaciology, "unit"},
    {"testWorkersClaim", testWorkersClaim, "unit"},
    {"testWorkersCeiling", testWorkersCeiling, "unit"},
    {"testExact", testExact, "unit"},
    {"testApprox", testApprox, "unit"},
    {"testBasinCompaction", testBasinCompaction, "unit"},
    {"testMacroGeomorphologyGates", testMacroGeomorphologyGates, "macro"},
    {"testMacroGeomorphologyEpochs", testMacroGeomorphologyEpochs, "macro-deep"},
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
    for (int a = 1; a < argc; ++a) {
        if (std::strcmp(argv[a], "--groups") == 0) {
            for (const Test& test : Tests)
                if (&test == &Tests[0] || std::none_of(Tests, &test, [&](const Test& before) { return std::strcmp(before.group, test.group) == 0; }))
                    std::cout << test.group << '\n';
            return 0;
        }
        if (std::strcmp(argv[a], "--group") == 0 && a + 1 < argc) group = argv[++a];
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
