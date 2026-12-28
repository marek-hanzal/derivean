#include "three-band-terrain/ThreeBandTerrainTests.hpp"

#include <cstdio>

namespace derivean::engine::test {

bool checkThreeBandTerrain() {
    const bool bandA = checkBandAAnalyticalContouring();
    const bool bandB = checkBandBBreaklineMeshlets();
    const bool bandC = checkBandCHorizonEnvelopePyramid();
    std::printf("[three-band-terrain] summary | bandA=%s bandB=%s bandC=%s\n", bandA ? "PASS" : "FAIL",
                bandB ? "PASS" : "FAIL", bandC ? "PASS" : "FAIL");
    return bandA && bandB && bandC;
}

} // namespace derivean::engine::test
