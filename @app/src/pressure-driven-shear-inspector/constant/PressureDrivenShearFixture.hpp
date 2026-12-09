#pragma once

namespace derivean::application::ui {

// A meter-scale reservoir head gives measurable traction with the same narrow, slow-flowing gap.
inline constexpr double pressureShearMaximumHeadMeters = 1.0;
inline constexpr double pressureShearReferenceHeadMeters = pressureShearMaximumHeadMeters / 2.0;

} // namespace derivean::application::ui
