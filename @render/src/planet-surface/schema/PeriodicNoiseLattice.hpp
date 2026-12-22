#pragma once

#include <glm/vec3.hpp>
#include <vector>

namespace derivean::render::world {

// Precomputed periodic 3D lattice storing deterministic Worley feature points and unit Perlin gradients.
struct PeriodicNoiseLattice {
    int periodCells = 1;
    std::vector<glm::vec3> featurePoints;
    std::vector<glm::vec3> unitGradients;
};

} // namespace derivean::render::world
