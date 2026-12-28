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
    const bool bandBCReviews = checkBandBCReviewRegressions();
    std::printf("[three-band-terrain] summary | bandACorners=%s bandAInternalCsg=%s bandABCoupling=%s "
                "bandBMeshlets=%s bandBStitching=%s bandCHorizon=%s bandBCReviews=%s\n",
                bandACorners ? "PASS" : "FAIL", bandAInternalCsg ? "PASS" : "FAIL", bandABCoupling ? "PASS" : "FAIL",
                bandBMeshlets ? "PASS" : "FAIL", bandBStitching ? "PASS" : "FAIL", bandCHorizon ? "PASS" : "FAIL",
                bandBCReviews ? "PASS" : "FAIL");
    return bandACorners && bandAInternalCsg && bandABCoupling && bandBMeshlets && bandBStitching && bandCHorizon &&
           bandBCReviews;
}

} // namespace derivean::engine::test
