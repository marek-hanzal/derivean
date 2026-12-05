#pragma once

#include <array>
#include <cstdint>
#include <string>
#include <string_view>
#include <vector>

namespace derivean::planet {

struct Planet;

// Strongly-typed planetary state ownership bitmask for compile-time & startup DAG verification.
enum class GeologyField : uint32_t {
    None        = 0u,
    Mantle      = 1u << 0,
    Crust       = 1u << 1,
    Lid         = 1u << 2,
    Tectonics   = 1u << 3,
    Elevation   = 1u << 4,
    Ocean       = 1u << 5,
    Hydrology   = 1u << 6,
    Ice         = 1u << 7,
    Climate     = 1u << 8,
    Carbon      = 1u << 9,
    Impacts     = 1u << 10,
    Landform    = 1u << 11,
    Fabric      = 1u << 12,
    Events      = 1u << 13,
    Ledger      = 1u << 14,
    Rivers      = 1u << 15,
    StepScratch = 1u << 16,
    Clock       = 1u << 17,
};

constexpr GeologyField operator|(GeologyField a, GeologyField b) noexcept {
    return static_cast<GeologyField>(static_cast<uint32_t>(a) | static_cast<uint32_t>(b));
}

constexpr GeologyField operator&(GeologyField a, GeologyField b) noexcept {
    return static_cast<GeologyField>(static_cast<uint32_t>(a) & static_cast<uint32_t>(b));
}

constexpr bool hasField(GeologyField mask, GeologyField flag) noexcept {
    return (static_cast<uint32_t>(mask) & static_cast<uint32_t>(flag)) != 0u;
}

enum class GeologyNodeKind : uint8_t {
    Process = 0,       // Zero-flux toggleable physical process (safe to disable for ablation)
    Equilibration = 1, // Hydro-isostatic / sea-level invariant solver (cannot be disabled)
    Boundary = 2,      // Coupled clock/ledger/reconciliation boundary (cannot be disabled)
};

// Mutually-exclusive branch scope used by the static equilibration invariant verifier.
enum class GeologyBranch : uint8_t {
    Always = 0,
    WetLand = 1,
    WetOcean = 2,
    Dry = 3,
    PostImpact = 4,
};

struct GeologyNodeSpec {
    std::string_view id{};
    std::string_view parent{};
    GeologyNodeKind kind{GeologyNodeKind::Boundary};
    GeologyBranch branch{GeologyBranch::Always};
    GeologyField reads{GeologyField::None};
    GeologyField writes{GeologyField::None};
    std::array<std::string_view, 3> after{};
    bool marksElevationDirty{false};
    bool clearsEquilibrationDirty{false};
    bool requiresEquilibratedElevation{false};
};

struct GeologyPipelineConfig {
    // Process node IDs or aliases (e.g. "aeolian", "coast", "fluvial", "impacts", "landform") to skip.
    std::vector<std::string> disabledProcesses;
};

struct GeologyNodeEvent {
    std::string_view nodeId{};
    std::string_view parentId{};
    GeologyNodeKind kind{GeologyNodeKind::Process};
    bool isSubStage{false};
    bool executed{true};
    uint64_t elapsedUs{0};
    double dtYears{0.0};
    int substepIndex{-1};
};

// Optional zero-overhead forensic observer attached by offline CLI/tests (`nullptr` in production).
struct GeologyObserver {
    virtual ~GeologyObserver() = default;
    virtual void onAttemptBegin(const Planet&, double /*dtYears*/, int /*attempt*/) noexcept {}
    virtual void beforeNode(const Planet& planet, const GeologyNodeEvent& event) noexcept = 0;
    virtual void afterNode(const Planet& planet, const GeologyNodeEvent& event) noexcept = 0;
    virtual void onAttemptEnd(const Planet&, bool /*committed*/) noexcept {}
};

struct CompiledGeologyPipeline {
    bool valid{false};
    bool canonical{false};
    std::string error;
    std::vector<GeologyNodeSpec> nodes;
    std::vector<uint8_t> enabled;

    [[nodiscard]] int indexOf(std::string_view id) const noexcept {
        for (size_t i = 0; i < nodes.size(); ++i)
            if (nodes[i].id == id) return int(i);
        return -1;
    }

    [[nodiscard]] bool isEnabled(std::string_view id) const noexcept {
        const int idx = indexOf(id);
        return idx >= 0 && size_t(idx) < enabled.size() && enabled[size_t(idx)] != 0;
    }
};

} // namespace derivean::planet
