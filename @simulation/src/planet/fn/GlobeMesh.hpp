#pragma once

#include "planet/type/GlobeMesh.hpp"
#include "planet/type/Planet.hpp"
#include "planet/type/World.hpp"

namespace derivean::core { class Workers; }

namespace derivean::planet {

// Builds the full 3D planet globe mesh from the icosahedral triangulation (optionally parallelized across `workers`).
// Set `subdivide = false` for fast live-evolution previews directly on the simulation mesh.
GlobeMeshData buildGlobeMesh(const Planet& planet, core::Workers* workers = nullptr, bool subdivide = true);
GlobeMeshData buildGlobeMesh(const World& world, core::Workers* workers = nullptr);

} // namespace derivean::planet
