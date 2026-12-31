#pragma once

#include "ui/diagnostics/schema/PerformanceOverlayContext.hpp"
#include "ui/diagnostics/schema/PerformanceOverlayLines.hpp"
#include "ui/diagnostics/schema/PerformanceRollingSummary.hpp"

#include <format>
#include <string>
#include <string_view>

namespace derivean::application::ui {

[[nodiscard]] inline PerformanceOverlayLines formatPerformanceOverlay(const PerformanceRollingSummary& summary,
                                                                      const PerformanceOverlayContext& context) {
    PerformanceOverlayLines lines{};
    if (summary.sampleCount == 0U) {
        lines.performanceLine = "-- FPS · -- ms (p99 --) · CPU -- · GPU enc -- ms";
    } else {
        lines.performanceLine =
            std::format("{:.1f} FPS · {:.1f} ms (p99 {:.1f}) · CPU {:.1f} · GPU enc {:.1f} ms", summary.framesPerSecond,
                        summary.averageFrameTimeMilliseconds, summary.ninetyNinthPercentileFrameTimeMilliseconds,
                        summary.averageCpuWorkMilliseconds, summary.averageGpuEncodeMilliseconds);
    }

    lines.rendererLine = std::format("Band A {}/{} · Band B {} · Surfels {} · {}x{}", context.brickPoolUsedCount,
                                     context.brickPoolCapacityCount, context.activeMeshletCount,
                                     context.activeSurfelCount, context.renderWidthPixels, context.renderHeightPixels);

    const std::string_view commitHash =
        context.buildCommitShortHash.empty() ? std::string_view{"unknown"} : context.buildCommitShortHash;
    if (!context.hasPlanet) {
        lines.contextLine = std::format("No planet · {}", commitHash);
    } else if (context.surfaceModeActive) {
        const std::string_view archetypeLabel =
            context.dominantArchetypeLabel.empty() ? std::string_view{"Surface"} : context.dominantArchetypeLabel;
        lines.contextLine = std::format("{} · Seed {} · {}", archetypeLabel, context.planetSeed, commitHash);
    } else {
        lines.contextLine = std::format("Orbital · Seed {} · {}", context.planetSeed, commitHash);
    }
    if (context.clayGeometryMode) {
        lines.contextLine += " · CLAY";
    }
    return lines;
}

} // namespace derivean::application::ui
