#pragma once

#include "planet/type/GlobeMesh.hpp"
#include "planet/type/Planet.hpp"
#include "planet/type/World.hpp"

namespace derivean::core { class Workers; }

namespace derivean::planet {

// Builds the full 3D planet globe mesh at semantic display quality (optionally parallelized across `workers`).
GlobeMeshData buildGlobeMesh(const Planet& planet, GlobeMeshQuality quality, core::Workers* workers = nullptr);
GlobeMeshData buildGlobeMesh(const Planet& planet, core::Workers* workers = nullptr, bool subdivide = true);
GlobeMeshData buildGlobeMesh(const World& world, core::Workers* workers = nullptr);

} // namespace derivean::planet
