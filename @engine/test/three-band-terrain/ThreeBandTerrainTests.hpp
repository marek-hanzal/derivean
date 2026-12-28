#pragma once

namespace derivean::engine::test {

[[nodiscard]] bool checkBandAAnalyticalContouring();
[[nodiscard]] bool checkBandAInternalBeddingCsg();
[[nodiscard]] bool checkBandABAnalyticalVolumeCoupling();
[[nodiscard]] bool checkBandBBreaklineMeshlets();
[[nodiscard]] bool checkBandBMeshletStitchingAndBatch();
[[nodiscard]] bool checkBandCHorizonEnvelopePyramid();
[[nodiscard]] bool checkBandBCReviewRegressions();
[[nodiscard]] bool checkThreeBandTerrain();

} // namespace derivean::engine::test
