#include "three-band-terrain/ThreeBandTerrainTests.hpp"

#include <cstdio>

namespace derivean::engine::test {

bool checkThreeBandTerrain() {
    const bool bandACorners = checkBandAAnalyticalContouring();
    const bool bandAInternalCsg = checkBandAInternalBeddingCsg();
    const bool bandABCoupling = checkBandABAnalyticalVolumeCoupling();
    const bool bandBMeshlets = checkBandBBreaklineMeshlets();
    const bool bandBStitching = checkBandBMeshletStitchingAndBatch();
    const bool bandCHorizon = checkBandCHorizonEnvelopePyramid();
    std::printf("[three-band-terrain] summary | bandACorners=%s bandAInternalCsg=%s bandABCoupling=%s "
                "bandBMeshlets=%s bandBStitching=%s bandCHorizon=%s\n",
                bandACorners ? "PASS" : "FAIL", bandAInternalCsg ? "PASS" : "FAIL", bandABCoupling ? "PASS" : "FAIL",
                bandBMeshlets ? "PASS" : "FAIL", bandBStitching ? "PASS" : "FAIL", bandCHorizon ? "PASS" : "FAIL");
    return bandACorners && bandAInternalCsg && bandABCoupling && bandBMeshlets && bandBStitching && bandCHorizon;
}

} // namespace derivean::engine::test
