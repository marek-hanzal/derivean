#pragma once

#include <array>
#include <cstdint>
#include <string>
#include <string_view>
#include <vector>

namespace derivean::geomorphology {

struct CascadeTile;

// Strongly-typed tile field ownership bitmask driving compile/build-time cascade DAG verification.
enum class CascadeField : uint32_t {
    None           = 0u,
    Elevation      = 1u << 0,
    Bedrock        = 1u << 1,
    Sediment       = 1u << 2,
    Water          = 1u << 3,
    Ice            = 1u << 4,
    RiverDischarge = 1u << 5,
    Lithology      = 1u << 6,
    Slope          = 1u << 7,
};

constexpr CascadeField operator|(CascadeField a, CascadeField b) noexcept {
    return static_cast<CascadeField>(static_cast<uint32_t>(a) | static_cast<uint32_t>(b));
}

constexpr CascadeField operator&(CascadeField a, CascadeField b) noexcept {
    return static_cast<CascadeField>(static_cast<uint32_t>(a) & static_cast<uint32_t>(b));
}

constexpr bool hasField(CascadeField mask, CascadeField flag) noexcept {
    return (static_cast<uint32_t>(mask) & static_cast<uint32_t>(flag)) != 0u;
}

enum class CascadeNodeKind : uint8_t {
    Process       = 0, // Toggleable physical refinement pass (safe to disable for ablation)
    Equilibration = 1, // Zero-drift conservation / slope invariant solver (cannot be disabled)
    Boundary      = 2, // Parent top-down sampling / apron boundary setup (cannot be disabled)
};

struct CascadeNodeSpec {
    std::string_view id{};
    std::string_view phase{};
    CascadeNodeKind kind{CascadeNodeKind::Boundary};
    CascadeField reads{CascadeField::None};
    CascadeField writes{CascadeField::None};
    std::array<std::string_view, 3> after{};
    bool clearsConservationDirty{false}; // strictly valid only on `CascadeNodeKind::Equilibration`
    bool intraPhaseStaleOk{false};       // allowed only within same `phase` before equilibration
};

struct CascadePipelineConfig {
    // Process node IDs or short aliases ("relief", "fluvial", "glacial", "coastal", "volcanic") to skip.
    std::vector<std::string> disabledProcesses;
};

struct CascadeNodeEvent {
    std::string_view nodeId{};
    std::string_view phase{};
    CascadeNodeKind kind{CascadeNodeKind::Process};
    bool executed{true};
    uint64_t elapsedUs{0};
    double maxAbsElevationDeltaM{0.0};
};

// Optional zero-overhead observer for forensic tests and profiling (`nullptr` in production).
struct CascadeObserver {
    virtual ~CascadeObserver() = default;
    virtual void beforeNode(const CascadeTile& tile, const CascadeNodeEvent& event) noexcept = 0;
    virtual void afterNode(const CascadeTile& tile, const CascadeNodeEvent& event) noexcept = 0;
};

struct CompiledCascadePipeline {
    bool valid{false};
    bool canonical{false};
    std::string error;
    std::vector<CascadeNodeSpec> nodes;
    std::vector<uint8_t> enabled;

    [[nodiscard]] int indexOf(std::string_view id) const noexcept {
        for (size_t i = 0; i < nodes.size(); ++i)
            if (nodes[i].id == id) return int(i);
        return -1;
    }

    [[nodiscard]] bool isEnabled(std::string_view id) const noexcept {
        const int idx = indexOf(id);
        return idx >= 0 && size_t(idx) < enabled.size() && enabled[size_t(idx)] != 0u;
    }

    [[nodiscard]] std::vector<std::string> disabledNodeIds() const {
        std::vector<std::string> out;
        for (size_t i = 0; i < nodes.size() && i < enabled.size(); ++i)
            if (enabled[i] == 0u) out.emplace_back(nodes[i].id);
        return out;
    }
};

} // namespace derivean::geomorphology
