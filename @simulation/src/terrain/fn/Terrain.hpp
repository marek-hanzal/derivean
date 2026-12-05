#pragma once

#include "terrain/type/TerrainBreakdown.hpp"
#include "terrain/type/TerrainColumn.hpp"
#include "terrain/type/TerrainContext.hpp"

#include <cstdint>

namespace derivean::grid { struct TriangleSample; }

namespace derivean::terrain {

// Applies contact alteration to the original floor material, including an edited substrate.
material::Material volcanicContactMaterial(material::Material material, double altitude, const TerrainColumn& column);

// Height of the liquid boundary below the air, or DryWaterLevel for a dry column.
double waterSurface(const TerrainColumn& column);

// The local saline surface, including retained seawater at its own head.
double marineSurface(const TerrainColumn& column);

// Highest solid natural surface elevation (ground, or floating sea-ice freeboard when present).
double solidSurface(const TerrainColumn& column);

// Material at the highest solid natural surface (Material::Ice on floating sea ice, else column.surface).
material::Material surfaceMaterial(const TerrainColumn& column);

// Unified snow cover fraction [0..1] shared identically by WorldQuery (3D terrain cover & Snow/Ice),
// GlobeMesh (3D globe map), and SphereClouds (snowline parity).
double snowCover(double tempK, double aboveSea, double slope, double precip);

// Lock-free terrain column evaluation on S^2.
// `filterMeters` > 0 applies smooth analytic Nyquist low-pass filtering for coarse LOD grids.
TerrainColumn sampleTerrain(const TerrainContext& ctx, geometry::Vec3 unitDir, int32_t* cellHint = nullptr,
                            double filterMeters = 0.0, TerrainBreakdown* breakdown = nullptr);
TerrainColumn sampleTerrain(const TerrainContext& ctx, const grid::TriangleSample& tri, geometry::Vec3 unitDir,
                            double filterMeters = 0.0, int32_t coarseFace = -1,
                            TerrainBreakdown* breakdown = nullptr);

// Solid terrain material at `(unitDir, altitude)` from a pre-evaluated terrain column (Air above ground).
material::Material solidAt(const TerrainColumn& col, geometry::Vec3 unitDir, double altitude);

// Underlying solid bedrock material beneath surface cover for charts/stratigraphy (never Air or soil cover; DREV-032).
material::Material bedrockAt(const TerrainColumn& col, geometry::Vec3 unitDir);

} // namespace derivean::terrain
