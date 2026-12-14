#pragma once
#include "material-geometry/schema/MaterialVolume.hpp"
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include "matter-field/schema/MaterialFieldSample.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <cstdint>
#include <expected>
#include <string>

namespace derivean::world {
// Exact arithmetic on the committed binary64 inputs. Retain the rationals for sign tests or enclosures.
[[nodiscard]] ExactMaterialFieldGeometry exactMaterialFieldGeometry(const MaterialVolume& extent);
[[nodiscard]] ExactMaterialFieldVector exactMaterialFieldPosition(Vector3Double positionMeters);
[[nodiscard]] ExactMaterialFieldNumber exactMaterialFieldDensity(double integral, Vector3Double derivativePerMeter,
                                                                 const ExactMaterialFieldGeometry& geometry,
                                                                 const ExactMaterialFieldVector& positionMeters);

// Keep the common positive volume factor until the sample is rounded.
[[nodiscard]] ExactMaterialFieldNumber exactMaterialFieldDensityTimesVolume(
    double integral, Vector3Double derivativePerMeter, const ExactMaterialFieldGeometry& geometry,
    const ExactMaterialFieldVector& positionMeters);

// First moments are relative to the supplied origin. Reuse the same moments for every field.
[[nodiscard]] ExactMaterialFieldNumber integrateExactMaterialField(
    double integral, Vector3Double derivativePerMeter, const ExactMaterialFieldGeometry& geometry,
    const ExactMaterialFieldNumber& volumeCubicMeters, const ExactMaterialFieldVector& firstMomentMetersToFourth,
    const ExactMaterialFieldVector& originMeters);

// Use exact clipped or contact coordinates when available. As with the binary64 sampler,
// the geometry caller establishes that the position belongs to the owner's closed support.
[[nodiscard]] std::expected<MaterialFieldSample, std::string> sampleExactMaterialField(
    const MaterialFields& fields, std::uint32_t point, const ExactMaterialFieldVector& positionMeters);
} // namespace derivean::world
