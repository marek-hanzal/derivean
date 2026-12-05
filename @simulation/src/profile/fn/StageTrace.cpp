#include "profile/fn/StageTrace.hpp"

namespace derivean::profile {
namespace {

thread_local StageTraceSink* ActiveTraceSlot{nullptr};

} // namespace

StageTraceSink* activeStageTrace() noexcept {
    return ActiveTraceSlot;
}

void setActiveStageTrace(StageTraceSink* sink) noexcept {
    ActiveTraceSlot = sink;
}

} // namespace derivean::profile
