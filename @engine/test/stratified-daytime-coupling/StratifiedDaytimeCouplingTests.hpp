#pragma once

namespace derivean::engine::test {

[[nodiscard]] bool checkPorousSurfaceFlowCouplingTests();
[[nodiscard]] bool checkIversonLandslideAndValleyDammingTests();
[[nodiscard]] bool checkCoseismicAndAeolianCausalityTests();
[[nodiscard]] bool checkImpactorExcavationTests();
[[nodiscard]] bool checkDirtyRegionBudgetAndDeterminismTests();
[[nodiscard]] bool checkStratifiedDaytimeCoupling();

} // namespace derivean::engine::test
