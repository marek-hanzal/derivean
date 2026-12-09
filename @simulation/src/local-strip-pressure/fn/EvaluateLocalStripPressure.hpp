#pragma once

#include "floating-elastic-strip/schema/FloatingElasticStripGeometry.hpp"
#include "local-strip-pressure/schema/LocalStripPressureReading.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::localStripPressure {

// Compare the same local pressure ramp with an intact strip and a prepared open face.
// The communicating reservoir has fixed volume. The face lies before cutFaceIndex.
[[nodiscard]] std::optional<LocalStripPressureReading> evaluateLocalStripPressure(
    const floatingElasticStrip::FloatingElasticStripGeometry& geometry, std::span<const double> thicknessesMeters,
    std::size_t loadedCellIndex, std::size_t cutFaceIndex, double appliedPressurePascals);

} // namespace derivean::simulation::localStripPressure
