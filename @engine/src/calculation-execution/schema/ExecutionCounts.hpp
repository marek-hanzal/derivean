#pragma once
#include <cstdint>

namespace derivean::engine::execution {
struct ExecutionCounts {
    std::uint64_t evaluations = 0;
    std::uint64_t batches = 0;
    std::uint64_t repetitions = 0;
    std::uint64_t subdivisions = 0;
    std::uint64_t wakes = 0;
    std::uint64_t acceptedIntervals = 0;
    std::uint64_t refinementWork = 0;
    std::uint64_t spatialRepairs = 0;
    std::uint64_t refinedParents = 0;
    std::uint64_t invalidatedReaders = 0;
    std::uint64_t deferredRefinements = 0;
    std::uint64_t copiedFieldBytes = 0;
    std::uint64_t peakCandidateBytes = 0;
};
} // namespace derivean::engine::execution
