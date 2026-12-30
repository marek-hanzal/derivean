#pragma once

#include <glm/vec3.hpp>

namespace derivean::application::catalog {

struct CatalogCameraState {
    glm::vec3 targetMeters{0.0f, 1.5f, 0.0f};
    float azimuthRadians = 0.6632251f;
    float elevationRadians = 0.4188790f;
    float distanceMeters = 9.0f;
    float minimumDistanceMeters = 0.8f;
    float maximumDistanceMeters = 96.0f;
    float verticalFieldOfViewRadians = 0.6981317f;
};

} // namespace derivean::application::catalog
