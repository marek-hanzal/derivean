#include "three-band-terrain/ThreeBandTerrainTests.hpp"

#include <cstdio>

namespace derivean::engine::test {

bool checkThreeBandTerrain() {
    const bool bandBMeshlets = checkBandBBreaklineMeshlets();
    const bool bandBStitching = checkBandBMeshletStitchingAndBatch();
    const bool bandCHorizon = checkBandCHorizonEnvelopePyramid();
    const bool bandBCReviews = checkBandBCReviewRegressions();
    std::printf("[three-band-terrain] summary | bandBMeshlets=%s bandBStitching=%s bandCHorizon=%s "
                "bandBCReviews=%s\n",
                bandBMeshlets ? "PASS" : "FAIL", bandBStitching ? "PASS" : "FAIL", bandCHorizon ? "PASS" : "FAIL",
                bandBCReviews ? "PASS" : "FAIL");
    return bandBMeshlets && bandBStitching && bandCHorizon && bandBCReviews;
}

} // namespace derivean::engine::test
