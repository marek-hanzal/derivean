#pragma once

#include <chrono>
#include <cstdint>
#include <string_view>

namespace derivean::profile {

enum class StagePayloadKind : uint8_t {
    None = 0,
    Landform = 1,
};

// Optional thread-local hook receiving sub-stage begin/end events for offline forensic attribution.
// Zero overhead in production builds/runs where `activeStageTrace() == nullptr`.
struct StageTraceSink {
    virtual ~StageTraceSink() = default;
    virtual void onStageBegin(std::string_view stageId, std::string_view parentId, int substep,
                              StagePayloadKind payloadKind, const void* payload) noexcept = 0;
    virtual void onStageEnd(std::string_view stageId, std::string_view parentId, uint64_t elapsedUs,
                            int substep, StagePayloadKind payloadKind, const void* payload) noexcept = 0;
};

StageTraceSink* activeStageTrace() noexcept;
void setActiveStageTrace(StageTraceSink* sink) noexcept;

class ScopedStageTraceSink {
public:
    explicit ScopedStageTraceSink(StageTraceSink* sink) noexcept : previous_(activeStageTrace()) {
        setActiveStageTrace(sink);
    }
    ~ScopedStageTraceSink() { setActiveStageTrace(previous_); }
    ScopedStageTraceSink(const ScopedStageTraceSink&) = delete;
    ScopedStageTraceSink& operator=(const ScopedStageTraceSink&) = delete;

private:
    StageTraceSink* previous_{nullptr};
};

class ScopedStageTrace {
public:
    ScopedStageTrace(std::string_view stageId, std::string_view parentId, int substep = -1,
                     StagePayloadKind kind = StagePayloadKind::None,
                     const void* beforePayload = nullptr, const void* afterPayload = nullptr) noexcept
        : sink_(activeStageTrace()), stageId_(stageId), parentId_(parentId), substep_(substep),
          kind_(kind), afterPayload_(afterPayload ? afterPayload : beforePayload) {
        if (sink_) {
            sink_->onStageBegin(stageId_, parentId_, substep_, kind_, beforePayload);
            start_ = std::chrono::steady_clock::now();
        }
    }

    ~ScopedStageTrace() {
        if (sink_) {
            const auto elapsed = std::chrono::duration_cast<std::chrono::microseconds>(
                std::chrono::steady_clock::now() - start_).count();
            sink_->onStageEnd(stageId_, parentId_, uint64_t(elapsed > 0 ? elapsed : 0),
                              substep_, kind_, afterPayload_);
        }
    }

    ScopedStageTrace(const ScopedStageTrace&) = delete;
    ScopedStageTrace& operator=(const ScopedStageTrace&) = delete;

private:
    StageTraceSink* sink_{nullptr};
    std::string_view stageId_;
    std::string_view parentId_;
    int substep_{-1};
    StagePayloadKind kind_{StagePayloadKind::None};
    const void* afterPayload_{nullptr};
    std::chrono::steady_clock::time_point start_{};
};

} // namespace derivean::profile
