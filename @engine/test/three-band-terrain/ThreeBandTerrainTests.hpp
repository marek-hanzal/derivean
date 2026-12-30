#pragma once

namespace derivean::engine::test {

[[nodiscard]] bool checkBandBBreaklineMeshlets();
[[nodiscard]] bool checkBandBMeshletStitchingAndBatch();
[[nodiscard]] bool checkBandCHorizonEnvelopePyramid();
[[nodiscard]] bool checkBandBCReviewRegressions();
[[nodiscard]] bool checkThreeBandTerrain();

} // namespace derivean::engine::test
