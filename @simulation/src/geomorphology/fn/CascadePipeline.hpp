#pragma once

#include "geomorphology/type/CascadePipeline.hpp"

#include <span>
#include <string>

namespace derivean::geomorphology {

// Canonical declarative node table for the cubed-sphere tile refinement DAG.
std::span<const CascadeNodeSpec> canonicalCascadeNodes() noexcept;

// Validates an arbitrary tile node table (acyclicity, topological order, conservation invariants,
// and Process-only disable overrides) and returns a flat compiled execution plan.
CompiledCascadePipeline validateCascadePipeline(std::span<const CascadeNodeSpec> specs,
                                                const CascadePipelineConfig& config = {});

// Compiles the canonical tile pipeline with optional Process-node ablation overrides.
CompiledCascadePipeline compileCascadePipeline(const CascadePipelineConfig& config = {});

// Cached default production pipeline (compiled once, all nodes enabled, zero runtime allocations).
const CompiledCascadePipeline& defaultCascadePipeline() noexcept;

// Formats a `CascadeField` bitmask as a comma-separated list of field names.
std::string formatCascadeFields(CascadeField mask);

// Formats a compiled cascade pipeline as compact text or a Mermaid `flowchart TD` diagram.
std::string formatCascadePipeline(const CompiledCascadePipeline& plan, bool mermaid = false);

} // namespace derivean::geomorphology
