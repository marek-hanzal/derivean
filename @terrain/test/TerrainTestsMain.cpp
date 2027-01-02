#include "branchless-math/TerrainBranchlessMathTests.hpp"
#include "hot-cold-splitting/TerrainHotColdSplittingTests.hpp"
#include "meso-parity/MesoAndWorldLockParityTests.hpp"
#include "predictive-streaming/TerrainPredictiveStreamingTests.hpp"
#include "spatial-layout/SpatialLayoutTests.hpp"

#include <cstdio>
#include <set>
#include <string>
#include <string_view>

int main(int argumentCount, char** argumentValues) try {
    std::set<std::string> selectedSuites;
    for (int argumentIndex = 1; argumentIndex < argumentCount; ++argumentIndex) {
        if (std::string_view(argumentValues[argumentIndex]) == "--only" && argumentIndex + 1 < argumentCount) {
            selectedSuites.emplace(argumentValues[++argumentIndex]);
        }
    }
    const auto shouldRunSuite = [&](std::string_view suiteName) {
        return selectedSuites.empty() || selectedSuites.contains(std::string(suiteName));
    };

    const bool bijection =
        !shouldRunSuite("spatialLayoutBijection") || (derivean::terrain::test::checkSpatialLayout2DBijection() &&
                                                      derivean::terrain::test::checkSpatialLayout3DBijection());
    const bool mdspanAndTables = (!shouldRunSuite("spatialMdspan") && !selectedSuites.contains("spatial-mdspan")) ||
                                 derivean::terrain::test::checkSpatialMdspanAndConstevalTables();
    const bool parity =
        !shouldRunSuite("terrainGridParity") || (derivean::terrain::test::checkClipmapGridBitParity() &&
                                                 derivean::terrain::test::checkBrickPoolAndMesoGridBitParity());
    const bool benchmarks =
        !shouldRunSuite("spatialLayoutBenchmark") || (derivean::terrain::test::runClipmapSpatialBenchmarks() &&
                                                      derivean::terrain::test::runSpatialLayout2DAndRingBenchmarks() &&
                                                      derivean::terrain::test::runSpatialLayout3DLaplacianBenchmark());
    const bool predictiveStreaming =
        (!shouldRunSuite("predictiveStreaming") && !selectedSuites.contains("predictive-streaming")) ||
        derivean::terrain::test::checkTerrainPredictiveStreamingContracts();
    const bool branchlessMath = (!shouldRunSuite("branchlessMath") && !selectedSuites.contains("branchless-math")) ||
                                derivean::terrain::test::checkTerrainBranchlessMath();
    const bool mesoParity = (!shouldRunSuite("mesoParity") && !selectedSuites.contains("meso-parity")) ||
                            derivean::terrain::test::checkMesoAndWorldLockParity();
    const bool hotColdSplitting =
        (!shouldRunSuite("hotColdSplitting") && !selectedSuites.contains("hot-cold-splitting")) ||
        derivean::terrain::test::checkTerrainHotColdSplittingAndBenchmarks();

    std::printf("Terrain tests | spatialLayoutBijection=%s spatialMdspan=%s terrainGridParity=%s "
                "spatialLayoutBenchmark=%s predictiveStreaming=%s branchlessMath=%s mesoParity=%s "
                "hotColdSplitting=%s\n",
                bijection ? "PASS" : "FAIL", mdspanAndTables ? "PASS" : "FAIL", parity ? "PASS" : "FAIL",
                benchmarks ? "PASS" : "FAIL", predictiveStreaming ? "PASS" : "FAIL", branchlessMath ? "PASS" : "FAIL",
                mesoParity ? "PASS" : "FAIL", hotColdSplitting ? "PASS" : "FAIL");
    return (bijection && mdspanAndTables && parity && benchmarks && predictiveStreaming && branchlessMath &&
            mesoParity && hotColdSplitting)
               ? 0
               : 1;
} catch (...) {
    return 1;
}
