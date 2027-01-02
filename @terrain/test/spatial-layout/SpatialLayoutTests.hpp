#pragma once

namespace derivean::terrain::test {

[[nodiscard]] bool checkSpatialLayout2DBijection();
[[nodiscard]] bool checkSpatialLayout3DBijection();
[[nodiscard]] bool checkSpatialMdspanAndConstevalTables();
[[nodiscard]] bool checkClipmapGridBitParity();
[[nodiscard]] bool checkBrickPoolAndMesoGridBitParity();
[[nodiscard]] bool runClipmapSpatialBenchmarks();
[[nodiscard]] bool runSpatialLayout2DAndRingBenchmarks();
[[nodiscard]] bool runSpatialLayout3DLaplacianBenchmark();

} // namespace derivean::terrain::test
