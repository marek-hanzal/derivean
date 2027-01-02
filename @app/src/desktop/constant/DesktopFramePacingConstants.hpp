#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::application {

inline constexpr double quietLaptopBatteryCapHertz = 60.0;
inline constexpr double lowLatencyCapSixtyHertz = 60.0;
inline constexpr double lowLatencyCapOneHundredTwentyHertz = 120.0;
inline constexpr double quietModalTargetHertz = 30.0;
inline constexpr double quietUnfocusedTargetHertz = 15.0;
inline constexpr double hardwareVsyncRefreshMatchToleranceHertz = 0.5;

// Hold full active refresh rate briefly after any mouse or keyboard interaction inside menus/modals
// so hover states, button clicks, typing, and scrolling feel instantaneous (< 1 ms wake).
inline constexpr std::uint64_t quietInputWakeHoldNanoseconds = 350'000'000ULL;

// Poll operating-system AC/battery status periodically instead of issuing syscalls on every frame.
inline constexpr std::uint64_t powerSupplyPollIntervalNanoseconds = 2'000'000'000ULL;

// Two-stage hybrid frame pacer constants: coarse OS sleep down to the guard margin, then precision finish.
inline constexpr std::uint64_t precisionPacerCoarseSleepMarginNanoseconds = 2'000'000ULL;
inline constexpr std::uint64_t precisionPacerMaximumCoarseChunkNanoseconds = 12'000'000ULL;
inline constexpr std::uint64_t mcpInterruptiblePacerSliceNanoseconds = 2'000'000ULL;

inline constexpr int mcpMaximumEventWaitMilliseconds = 2;
inline constexpr int minimizedEventWaitMilliseconds = 100;
inline constexpr int defaultIdleEventWaitMilliseconds = 16;

inline constexpr std::size_t framePacingJitterSampleCapacity = 120U;
inline constexpr double framePacingJitterMaximumIntervalMilliseconds = 250.0;

} // namespace derivean::application
