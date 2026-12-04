#pragma once

#include "rheology/type/RheologyInput.hpp"

#include <memory>
#include <vector>

namespace derivean::core { class Workers; }

namespace derivean::rheology {

struct RheologyWorkspace;

struct RheologyWorkspaceDeleter {
    void operator()(RheologyWorkspace* ws) const noexcept;
};
using RheologyWorkspacePtr = std::unique_ptr<RheologyWorkspace, RheologyWorkspaceDeleter>;

struct LidFlow {
    std::vector<double> flux;             // m²/yr, positive from IcoEdge::left to IcoEdge::right
    std::vector<double> compression;      // N/m of available normal compression at a closed contact
    std::vector<double> localizedClosing; // m/yr of excess plastic shortening localized on each edge
    std::vector<double> localizedOpening; // m/yr of excess plastic extension on continental planets
};

// Allocates a reusable rheology + GMG-PCG workspace bound to the caller's lifetime (zero thread_local RAM).
RheologyWorkspacePtr makeRheologyWorkspace();

// Diagnostic motion, transport and contact compression from the same force balance.
void solveRheology(const RheologyContext& ctx, double dtYears, core::Workers* workers,
                   LidFlow& flow, RheologyWorkspace* ws = nullptr);
LidFlow solveRheology(const RheologyContext& ctx, double dtYears, core::Workers* workers = nullptr);

} // namespace derivean::rheology
