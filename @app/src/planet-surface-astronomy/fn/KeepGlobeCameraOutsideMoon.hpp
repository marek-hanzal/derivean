#pragma once

namespace derivean::engine::camera {
struct CameraState;
}

namespace derivean::simulation::astronomy {
struct LunarOrbitState;
}

namespace derivean::application {

void keepGlobeCameraOutsideMoon(engine::camera::CameraState& camera, const simulation::astronomy::LunarOrbitState& moon,
                                double planetRadiusMeters) noexcept;

} // namespace derivean::application
