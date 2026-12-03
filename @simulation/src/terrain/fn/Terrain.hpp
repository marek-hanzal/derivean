#pragma once

#include "planet/type/Planet.hpp"
#include "terrain/type/TerrainColumn.hpp"

#include <cstdint>

namespace derivean::grid { struct TriangleSample; }

namespace derivean::terrain {

// Applies contact alteration to the original floor material, including an edited substrate.
material::Material volcanicContactMaterial(material::Material material, double altitude, const TerrainColumn& column);

// Height of the liquid boundary below the air, or DryWaterLevel for a dry column.
double waterSurface(const TerrainColumn& column);

// The local saline surface, including retained seawater at its own head.
double marineSurface(const TerrainColumn& column);

// Unified snow cover fraction [0..1] shared identically by WorldQuery (3D terrain cover & Snow/Ice),
// GlobeMesh (3D globe map), and SphereClouds (snowline parity).
double snowCover(double tempK, double aboveSea, double slope, double precip);

// Lock-free terrain column evaluation on S^2 (reads immutable Planet only).
// `filterMeters` > 0 applies smooth analytic Nyquist low-pass filtering for coarse LOD grids.
TerrainColumn sampleTerrain(const planet::Planet& planet, geometry::Vec3 unitDir, int32_t* cellHint = nullptr,
                            double filterMeters = 0.0);
TerrainColumn sampleTerrain(const planet::Planet& planet, const grid::TriangleSample& tri, geometry::Vec3 unitDir,
                            double filterMeters = 0.0, int32_t coarseFace = -1);

// Solid terrain material at `(unitDir, altitude)` from a pre-evaluated terrain column (Air above ground).
material::Material solidAt(const planet::Planet& planet, const TerrainColumn& col, geometry::Vec3 unitDir,
                           double altitude);

// Underlying solid bedrock material beneath surface cover for charts/stratigraphy (never Air or soil cover; DREV-032).
material::Material bedrockAt(const planet::Planet& planet, const TerrainColumn& col, geometry::Vec3 unitDir);

} // namespace derivean::terrain
