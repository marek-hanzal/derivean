#pragma once

namespace derivean::engine::test {

[[nodiscard]] bool checkPorousSurfaceFlowCouplingTests();
[[nodiscard]] bool checkIversonLandslideAndValleyDammingTests();
[[nodiscard]] bool checkCoseismicAndAeolianCausalityTests();
[[nodiscard]] bool checkImpactorExcavationTests();
[[nodiscard]] bool checkDirtyRegionBudgetAndDeterminismTests();
[[nodiscard]] bool checkMultiFluidAndBoundaryContractTests();
[[nodiscard]] bool checkMultiFluidSliverTraceTests();
[[nodiscard]] bool checkMultiSpanArchAndDirectionalSeismicTests();
[[nodiscard]] bool checkLiveDaytimeOverlapConservationTests();
[[nodiscard]] bool checkLiveDaytimeEventIdempotenceTests();
[[nodiscard]] bool checkLiveDaytimeOverlapAndIdempotenceTests();
[[nodiscard]] bool checkLiveDaytimeBrickAndCollisionTests();
[[nodiscard]] bool checkLiveDaytimeEpochAndPinningTests();
[[nodiscard]] bool checkLiveDaytimeReviewRegressionTests();
[[nodiscard]] bool checkLiveDaytimeConcurrentCommitRollbackTests();
[[nodiscard]] bool checkLiveDaytimeRouteIndependenceAndArchiveTests();
[[nodiscard]] bool checkStratifiedDaytimeCoupling();

} // namespace derivean::engine::test
