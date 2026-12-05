#pragma once

#include <atomic>
#include <cstdint>

namespace derivean::planet {

enum class GeologyFailureReason : uint8_t {
    None = 0,
    Cancelled = 1,
    RheologyDidNotConverge = 2,
    FlexureDidNotConverge = 3,
    CrustCflExhausted = 4,
    NonFiniteState = 5,
    GlaciologyDidNotConverge = 6,
    HydroIsostaticDidNotConverge = 7,
};

inline const char* geologyFailureReasonLabel(GeologyFailureReason reason) noexcept {
    switch (reason) {
        case GeologyFailureReason::None: return "None";
        case GeologyFailureReason::Cancelled: return "Cancelled";
        case GeologyFailureReason::RheologyDidNotConverge: return "Rheology solver did not converge";
        case GeologyFailureReason::FlexureDidNotConverge: return "Flexure solver did not converge";
        case GeologyFailureReason::CrustCflExhausted: return "Crust transport CFL budget exhausted";
        case GeologyFailureReason::NonFiniteState: return "Non-finite geological state detected";
        case GeologyFailureReason::GlaciologyDidNotConverge: return "Glaciology solver did not converge";
        case GeologyFailureReason::HydroIsostaticDidNotConverge: return "Hydro-isostatic water-load closure did not converge";
    }
    return "Unknown geological failure";
}

// Transactional geological step retry & exhaustion policy.
struct GeologyStepPolicy {
    double minDtYears{1.0};
    int maxRetryHalvings{6};
    bool operator==(const GeologyStepPolicy&) const = default;
};

// Explicit outcome of the most recent transactional geological step attempt.
struct GeologyStepStatus {
    bool committed{true};
    GeologyFailureReason reason{GeologyFailureReason::None};
    double committedDtYears{};
    double lastAttemptDtYears{};
    int retriesUsed{};
    double lastRheologyForceError{};
    double lastFlexureResidual{};
    int lastCrustSubsteps{};
    double lastHydroCoupledDeltaM{};
    bool operator==(const GeologyStepStatus&) const = default;
};

// Deterministic fault injection hook for transactional rollback & caller-policy tests (unused in production).
enum class GeologyFaultKind : uint8_t {
    None = 0,
    RheologyNonConvergent = 1,
    FlexureNonConvergent = 2,
    CrustCflExhausted = 3,
    NonFiniteElevation = 4,
    GlaciologyNonConvergent = 5,
};

struct GeologyFaultInjection {
    GeologyFaultKind kind{GeologyFaultKind::None};
    int remainingFailures{0}; // >0 decrements per failing attempt; <0 fails every attempt permanently
    std::atomic<bool>* triggerCancelAfterFailure{nullptr}; // optional test hook to exercise mid-retry cancel
    bool operator==(const GeologyFaultInjection& o) const noexcept {
        return kind == o.kind && remainingFailures == o.remainingFailures
            && triggerCancelAfterFailure == o.triggerCancelAfterFailure;
    }
};

} // namespace derivean::planet
