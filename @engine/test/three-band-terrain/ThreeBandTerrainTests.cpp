#include "three-band-terrain/ThreeBandTerrainTests.hpp"

#include <cstdio>

namespace derivean::engine::test {

bool checkThreeBandTerrain() {
    const bool bandACorners = checkBandAAnalyticalContouring();
    const bool bandAInternalCsg = checkBandAInternalBeddingCsg();
    const bool bandBMeshlets = checkBandBBreaklineMeshlets();
    const bool bandBStitching = checkBandBMeshletStitchingAndBatch();
    const bool bandCHorizon = checkBandCHorizonEnvelopePyramid();
    std::printf("[three-band-terrain] summary | bandACorners=%s bandAInternalCsg=%s bandBMeshlets=%s "
                "bandBStitching=%s bandCHorizon=%s\n",
                bandACorners ? "PASS" : "FAIL", bandAInternalCsg ? "PASS" : "FAIL", bandBMeshlets ? "PASS" : "FAIL",
                bandBStitching ? "PASS" : "FAIL", bandCHorizon ? "PASS" : "FAIL");
    return bandACorners && bandAInternalCsg && bandBMeshlets && bandBStitching && bandCHorizon;
}

} // namespace derivean::engine::test
