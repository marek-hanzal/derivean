#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::simulation::history {

inline constexpr std::size_t historyCacheLineAlignmentBytes = 64U;
inline constexpr std::size_t defaultPagedArenaPageBytes = 4ULL << 20;
inline constexpr std::size_t defaultMaximumArenaBytes = 16ULL << 30;
inline constexpr std::size_t defaultPagedHistoryChannelRecordsPerPage = 4096U;
inline constexpr std::size_t defaultMaximumTechnicalRecordsPerChannel = 16'777'216ULL;
inline constexpr std::uint64_t invalidHistoryEventIdentifier = 0U;

} // namespace derivean::simulation::history
