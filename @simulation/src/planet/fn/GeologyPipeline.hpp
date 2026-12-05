#pragma once

#include "planet/type/GeologyPipeline.hpp"
#include "planet/type/GeologyStatus.hpp"

#include <atomic>
#include <span>
#include <string>

namespace derivean::core { class Workers; }

namespace derivean::planet {

struct Planet;

// Canonical declarative node table for the Deep-Time geological step DAG.
std::span<const GeologyNodeSpec> canonicalGeologyNodes() noexcept;

// Validates an arbitrary node specification table (acyclicity, ordering, equilibration invariants,
// and Process-only disable mask) and returns a flat compiled execution plan.
CompiledGeologyPipeline validateGeologyPipeline(std::span<const GeologyNodeSpec> specs,
                                                const GeologyPipelineConfig& config = {});

// Compiles the canonical geological pipeline with optional Process-node disable overrides.
CompiledGeologyPipeline compileGeologyPipeline(const GeologyPipelineConfig& config = {});

// Cached default production pipeline (compiled once, all nodes enabled, zero runtime allocations).
const CompiledGeologyPipeline& defaultGeologyPipeline() noexcept;

// Formats the compiled pipeline from its single-source registry (compact text or optional Mermaid).
std::string formatGeologyPipeline(const CompiledGeologyPipeline& plan, bool mermaid = false);

// Formats a `GeologyField` bitmask as a comma-separated list of domain names.
std::string formatGeologyFields(GeologyField mask);

// Runs one transactional geological step through an explicit compiled pipeline and optional observer.
GeologyStepStatus stepSingleGeologyWithPipeline(Planet& planet, double dtYears,
                                                const CompiledGeologyPipeline& pipeline,
                                                GeologyObserver* observer = nullptr,
                                                core::Workers* workers = nullptr,
                                                const std::atomic<bool>* cancel = nullptr);

// Advances `planet` up to `targetYears` using an explicit compiled pipeline and optional observer.
bool advanceGeologyWithPipeline(Planet& planet, double targetYears,
                                const CompiledGeologyPipeline& pipeline,
                                GeologyObserver* observer = nullptr,
                                core::Workers* workers = nullptr,
                                const std::atomic<bool>* cancel = nullptr,
                                double* committedYearsOut = nullptr);

} // namespace derivean::planet
