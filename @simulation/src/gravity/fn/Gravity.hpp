#pragma once
#include "gravity/schema/GravityMechanics.hpp"
#include "gravity/schema/GravityMechanicsError.hpp"
#include "gravity/schema/GravitySample.hpp"
#include <expected>
#include <stop_token>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::gravity {
// Use S01 fields from one validated immutable inventory. An explicit empty inventory has zero gravity.
[[nodiscard]] std::expected<GravityView, std::string> assembleGravityField(
    std::shared_ptr<const world::MaterialFields> fields);
[[nodiscard]] std::expected<GravitySample, std::string> gravityAt(const GravityView& field,
                                                                  core::Vector3Double positionMeters);
[[nodiscard]] std::expected<GravityMechanics, std::string> gravityMechanics(const GravityView& field);
[[nodiscard]] std::expected<GravityMechanics, GravityMechanicsError> gravityMechanicsWithDiagnostics(
    const GravityView& field, std::stop_token cancellation = {}, core::WorkQueue* workQueue = nullptr);
} // namespace derivean::simulation::gravity
