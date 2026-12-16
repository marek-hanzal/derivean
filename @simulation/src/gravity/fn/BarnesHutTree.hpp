#pragma once
#include "gravity/schema/GravityField.hpp"
#include "gravity/schema/GravitySample.hpp"
#include <cstddef>
#include <cstdint>
#include <expected>
#include <optional>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace derivean::simulation::gravity {
// Reusable per-worker scratch buffers for Barnes (1990) target-group tree traversal and Highway SIMD evaluation.
struct BarnesHutGroupScratch {
    std::vector<double> unsoftenedPositionsXMeters;
    std::vector<double> unsoftenedPositionsYMeters;
    std::vector<double> unsoftenedPositionsZMeters;
    std::vector<double> unsoftenedGravitationalParameters;
    std::vector<std::uint32_t> nearBodyEntries;
};

[[nodiscard]] std::expected<BarnesHutTree, std::string> buildBarnesHutTree(
    std::span<const core::Vector3Double> centroidsMeters, std::span<const double> massesKilograms,
    std::span<const double> equivalentRadiiMeters);

[[nodiscard]] std::expected<GravitySample, std::string> evaluateTreeSample(const GravityField& field,
                                                                           core::Vector3Double targetPositionMeters,
                                                                           double targetSofteningRadiusMeters,
                                                                           std::optional<std::size_t> excludedPoint);

[[nodiscard]] std::vector<std::uint32_t> collectBarnesHutTargetGroups(const BarnesHutTree& tree,
                                                                      std::uint32_t maximumGroupBodyCount);

[[nodiscard]] std::expected<void, std::pair<std::size_t, std::string>> evaluateBarnesHutTargetGroup(
    const GravityField& field, std::uint32_t groupNodeIndex, BarnesHutGroupScratch& scratch,
    std::span<GravitySample> groupSamplesOut);
} // namespace derivean::simulation::gravity
