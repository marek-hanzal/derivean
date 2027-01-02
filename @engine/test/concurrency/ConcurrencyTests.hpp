#pragma once

namespace derivean::engine::test {

[[nodiscard]] bool checkConcurrency();

namespace detail {

[[nodiscard]] bool checkConcurrencyLayoutAndRingBufferStress();
[[nodiscard]] bool checkConcurrencyContentionBenchmarks();
[[nodiscard]] bool checkConcurrencyQualityOfServiceAndAutosave();

} // namespace detail

} // namespace derivean::engine::test
