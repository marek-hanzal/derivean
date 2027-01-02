#pragma once

namespace derivean::engine::test {

[[nodiscard]] bool checkConcurrency();

namespace detail {

[[nodiscard]] bool checkConcurrencyLayoutAndRingBufferStress();
[[nodiscard]] bool checkConcurrencyContentionBenchmarks();
[[nodiscard]] bool checkConcurrencyQualityOfServiceAndAutosave();
[[nodiscard]] bool checkAsyncAutosaveWorkerConcurrencyContracts();

} // namespace detail

} // namespace derivean::engine::test
