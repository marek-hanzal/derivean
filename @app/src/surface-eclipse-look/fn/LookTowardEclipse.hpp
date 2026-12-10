#pragma once

namespace derivean::application {
struct SurfaceSkyObservation;
}

namespace derivean::engine::surfaceExplorer {
struct SurfaceExplorer;
}

namespace derivean::application {

[[nodiscard]] bool lookTowardEclipse(engine::surfaceExplorer::SurfaceExplorer& explorer,
                                     const SurfaceSkyObservation& observation, double planetRadiusMeters) noexcept;

} // namespace derivean::application
