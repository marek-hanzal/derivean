#pragma once

#include "render-graph/schema/RenderGraphAsyncSchedule.hpp"
#include "render-graph/schema/RenderGraphDefinition.hpp"

namespace derivean::render::renderGraph {

// Deterministic FrameGraph Async Compute Overlap Schedule Compiler:
//   1. Derives exact RAW, WAR, WAW, and explicit pass dependency edges across transient and persistent resources.
//   2. Verifies acyclicity via Kahn's topological sort and preserves strict FIFO Graphics queue ordering.
//   3. Schedules independent AsyncCompute passes into overlapping Graphics execution waves whenever slack exists,
//      coalesces independent intra-wave compute passes into minimal compute batches to reduce barriers, computes
//      exact cross-queue sync points, and marks Wave-0 auxiliary async command-buffer candidates.
//   4. Exhaustively validates zero unresolved RAW/WAR/WAW hazards before returning.
// References: O'Donnell (GDC 2017, Frostbite FrameGraph), Apple Metal Best Practices (Concurrent Compute & Render
// Encoding), Khronos Vulkan 1.3 Specification (Queue Families & Synchronization2; docs/credits.md).
[[nodiscard]] RenderGraphAsyncSchedule compileRenderGraphAsyncSchedule(const RenderGraphDefinition& definition);

} // namespace derivean::render::renderGraph
