#pragma once

namespace derivean::engine::test {

// Verifies linear bump arena alignment, overflow safety, PMR/STL adapters, WorkQueue thread-local isolation, and
// engine hot-path scratch-arena invariants.
[[nodiscard]] bool checkFrameArena();

} // namespace derivean::engine::test
