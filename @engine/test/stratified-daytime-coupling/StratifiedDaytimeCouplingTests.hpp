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
[[nodiscard]] bool checkLiveDaytimeRouteIndependenceAndArchiveTests();
[[nodiscard]] bool checkStratifiedDaytimeCoupling();

} // namespace derivean::engine::test
