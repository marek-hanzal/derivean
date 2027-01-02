#pragma once

#include "frame-profiler/schema/FrameProfilerSnapshot.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <span>
#include <string>
#include <string_view>

namespace derivean::application::ui {

[[nodiscard]] inline std::string formatCompactAllocatedBytes(std::uint64_t byteCount) {
    if (byteCount < 1024U) {
        return std::format("{} B", byteCount);
    }
    if (byteCount < 1024U * 1024U) {
        return std::format("{:.1f} KiB", static_cast<double>(byteCount) / 1024.0);
    }
    return std::format("{:.1f} MiB", static_cast<double>(byteCount) / (1024.0 * 1024.0));
}

[[nodiscard]] inline std::string_view compactOverlayZoneLabel(std::string_view fullZoneName) noexcept {
    struct ZoneDisplayAlias {
        std::string_view fullName;
        std::string_view compactLabel;
    };

    static constexpr std::array<ZoneDisplayAlias, 27U> aliases{{
        {"DesktopFrameTotal", "Frame"},
        {"EventPolling", "Events"},
        {"SurfaceSessionStep", "Surface"},
        {"SurfacePlayerCollision", "Collision"},
        {"SurfaceFlowStep", "Flow"},
        {"ScenePreparation", "Prepare"},
        {"VisibilityAndTerrainRender", "Render"},
        {"HudAndRmlUi", "HUD"},
        {"SwapchainPresent", "Present"},
        {"PlanetMapPreparation", "MapPrep"},
        {"AsyncCollisionShapeBuild", "JoltBake"},
        {"SurfaceFlowCatchUp", "FlowSync"},
        {"GpuVirtualShadowMaps", "VSM"},
        {"GpuVisibilityBuffer", "VisBuf"},
        {"GpuVisibilityResolve", "VisRes"},
        {"GpuDeferredShading", "Deferred"},
        {"GpuVirtualTerrainTexturing", "SVT"},
        {"GpuVisibilityBitmaskOcclusion", "VBAO"},
        {"GpuEpipolarGodRays", "GodRays"},
        {"GpuHorizonPanoramaSlice", "Horizon"},
        {"GpuHorizonPanoramaComposite", "HrzComp"},
        {"GpuTemporalSuperResolution", "TSR"},
        {"GpuAdaptiveTerrainQuadtree", "Terrain"},
        {"GpuFluidSynthesis", "Fluid"},
        {"GpuLightingClipmap", "Clipmap"},
        {"GpuGeometryUpload", "Upload"},
        {"GpuFilmicPostProcess", "Filmic"},
    }};
    for (const ZoneDisplayAlias& alias : aliases) {
        if (alias.fullName == fullZoneName) {
            return alias.compactLabel;
        }
    }
    constexpr std::size_t maximumFallbackCharacters = 10U;
    return fullZoneName.substr(0U, std::min(fullZoneName.size(), maximumFallbackCharacters));
}

[[nodiscard]] inline bool isAggregateWrapperZoneName(std::string_view zoneName) noexcept {
    return zoneName == "DesktopFrameTotal" || zoneName == "GpuSurfaceEncodeTotal";
}

[[nodiscard]] inline std::string formatTopZonesSegment(
    std::span<const engine::frameProfiler::FrameProfilerZoneSummary> zoneSummaries, std::size_t maximumDisplayZones) {
    std::string segment;
    std::size_t emittedCount = 0U;
    const auto appendEntry = [&](const engine::frameProfiler::FrameProfilerZoneSummary& summary) {
        if (!segment.empty()) {
            segment += ", ";
        }
        const double displayMilliseconds = summary.ninetyNinthPercentileMilliseconds > 0.0
                                               ? summary.ninetyNinthPercentileMilliseconds
                                               : summary.lastFrameMilliseconds;
        segment += std::format("{} {:.1f}", compactOverlayZoneLabel(summary.zoneName), displayMilliseconds);
        ++emittedCount;
    };
    for (const engine::frameProfiler::FrameProfilerZoneSummary& summary : zoneSummaries) {
        if (emittedCount >= maximumDisplayZones) {
            break;
        }
        if (isAggregateWrapperZoneName(summary.zoneName)) {
            continue;
        }
        appendEntry(summary);
    }
    if (emittedCount == 0U) {
        for (const engine::frameProfiler::FrameProfilerZoneSummary& summary : zoneSummaries) {
            if (emittedCount >= maximumDisplayZones) {
                break;
            }
            appendEntry(summary);
        }
    }
    return segment;
}

[[nodiscard]] inline std::string formatFrameProfilerSummaryLine(
    const engine::frameProfiler::FrameProfilerSnapshot& profiler) {
    if (!profiler.compileTimeEnabled) {
        return "Profiler off (0-instr release)";
    }
    if (profiler.rollingFrameSampleCount == 0U) {
        return "Profiler p99 -- ms · malloc --/f · WorkQ --%";
    }
    const int workQueuePercent =
        static_cast<int>(std::lround(std::clamp(profiler.workQueueUtilization, 0.0, 1.0) * 100.0));
    return std::format("Profiler p99 {:.1f} ms · malloc {}/f ({}) · WorkQ {}%",
                       profiler.ninetyNinthPercentileFrameTimeMilliseconds, profiler.mallocCountPerFrame,
                       formatCompactAllocatedBytes(profiler.allocatedBytesPerFrame), workQueuePercent);
}

[[nodiscard]] inline std::string formatFrameProfilerZonesLine(
    const engine::frameProfiler::FrameProfilerSnapshot& profiler) {
    if (!profiler.compileTimeEnabled) {
        return {};
    }
    const std::span<const engine::frameProfiler::FrameProfilerZoneSummary> cpuSpan{
        profiler.topCpuZones.data(), std::min<std::size_t>(profiler.topCpuZoneCount, profiler.topCpuZones.size())};
    const std::span<const engine::frameProfiler::FrameProfilerZoneSummary> gpuSpan{
        profiler.topGpuZones.data(), std::min<std::size_t>(profiler.topGpuZoneCount, profiler.topGpuZones.size())};

    const auto composeLine = [&](std::size_t cpuLimit, std::size_t gpuLimit) -> std::string {
        const std::string cpuSegment = formatTopZonesSegment(cpuSpan, cpuLimit);
        const std::string gpuSegment = formatTopZonesSegment(gpuSpan, gpuLimit);
        if (!cpuSegment.empty() && !gpuSegment.empty()) {
            return std::format("CPU: {} · GPU: {} ms", cpuSegment, gpuSegment);
        }
        if (!cpuSegment.empty()) {
            return std::format("CPU: {} ms", cpuSegment);
        }
        if (!gpuSegment.empty()) {
            return std::format("GPU: {} ms", gpuSegment);
        }
        return "Zones: collecting...";
    };

    constexpr std::size_t maximumZonesLineCharacters = 58U;
    const bool hasGpu = !gpuSpan.empty();
    std::string candidate = composeLine(hasGpu ? 2U : 3U, 2U);
    if (candidate.size() > maximumZonesLineCharacters && hasGpu) {
        candidate = composeLine(2U, 1U);
    }
    if (candidate.size() > maximumZonesLineCharacters) {
        candidate = composeLine(1U, hasGpu ? 1U : 2U);
    }
    return candidate;
}

} // namespace derivean::application::ui
